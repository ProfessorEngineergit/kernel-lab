//! ISO 10303-21 (STEP physical file) reader: entity table with parsed parameters.
//!
//! Only the DATA section is read. Values are kept as a small tree; references are entity ids.
//! Entity names and enumeration values are shared per file (one allocation per distinct name).
//!
//! The whole text is checked when it is opened, but an entity becomes a tree only once it is asked for:
//! of an assembly these take a gigabyte, and what puts it together looks at one in fifty.

use std::cell::{OnceCell, RefCell};
use std::collections::BTreeMap;
use std::rc::Rc;

#[derive(Clone, Debug)]
pub enum Val {
    Ref(u32),
    Num(f64),
    Str(String),
    Enum(Rc<str>),
    List(Vec<Val>),
    /// A typed parameter such as LENGTH_MEASURE(1.0).
    Typed(Rc<str>, Vec<Val>),
    Null,
    Derived,
}

impl Val {
    pub fn num(&self) -> Option<f64> {
        match self {
            Val::Num(x) => Some(*x),
            Val::Typed(_, v) => v.first().and_then(|x| x.num()),
            _ => None,
        }
    }
    pub fn r(&self) -> Option<u32> {
        if let Val::Ref(r) = self { Some(*r) } else { None }
    }
    pub fn list(&self) -> Option<&[Val]> {
        if let Val::List(l) = self { Some(l) } else { None }
    }
    pub fn flag(&self) -> Option<bool> {
        match self {
            Val::Enum(e) if &**e == "T" => Some(true),
            Val::Enum(e) if &**e == "F" => Some(false),
            _ => None,
        }
    }
    pub fn en(&self) -> Option<&str> {
        if let Val::Enum(e) = self { Some(e) } else { None }
    }
}

/// One entity: a simple record, or a complex one (several partial records: the first in
/// name and args, the others in `more`).
#[derive(Clone, Debug)]
pub struct Ent {
    name: Rc<str>,
    args: Vec<Val>,
    more: Vec<(Rc<str>, Vec<Val>)>,
}

impl Ent {
    pub fn name(&self) -> &str { &self.name }
    pub fn args(&self) -> &[Val] { &self.args }
    pub fn part(&self, n: &str) -> Option<&[Val]> {
        if &*self.name == n {
            return Some(&self.args);
        }
        self.more.iter().find(|p| &*p.0 == n).map(|p| &p.1[..])
    }
    /// The entity's names, more than one where it is written as a complex one, each with its arguments.
    pub fn parts(&self) -> impl Iterator<Item = (&str, &[Val])> {
        std::iter::once((&*self.name, &self.args[..])).chain(self.more.iter().map(|(n, a)| (&**n, &a[..])))
    }
    pub fn has(&self, n: &str) -> bool { &*self.name == n || self.more.iter().any(|p| &*p.0 == n) }
}

pub struct File<'s> {
    src: &'s [u8],
    idx: Vec<u32>,
    sparse: BTreeMap<u32, u32>,
    /// The entities asked for so far.
    ents: Vec<OnceCell<Box<Ent>>>,
    /// Where each entity stands in the text, and whether it is mere shape (`shape_only`).
    spans: Vec<([u32; 2], bool)>,
    words: RefCell<Words>,
    /// Written by this kernel: how well its solids close was judged when they were made.
    pub own: bool,
}

/// The originating system in the header of the files this kernel writes.
pub(crate) const SYSTEM: &str = "'bzk','bzk',''";

/// Names of entities that only others lead to: points, curves, surfaces, faces, and how they are drawn.
fn shape_only(name: &[u8]) -> bool {
    matches!(
        name,
        b"CARTESIAN_POINT" | b"DIRECTION" | b"VECTOR" | b"LINE" | b"CIRCLE" | b"ELLIPSE" | b"AXIS2_PLACEMENT_3D" | b"AXIS2_PLACEMENT_2D" | b"AXIS1_PLACEMENT"
            | b"VERTEX_POINT" | b"EDGE_CURVE" | b"ORIENTED_EDGE" | b"EDGE_LOOP" | b"VERTEX_LOOP" | b"FACE_BOUND" | b"FACE_OUTER_BOUND" | b"ADVANCED_FACE" | b"FACE_SURFACE"
            | b"PLANE" | b"CYLINDRICAL_SURFACE" | b"CONICAL_SURFACE" | b"SPHERICAL_SURFACE" | b"TOROIDAL_SURFACE" | b"DEGENERATE_TOROIDAL_SURFACE"
            | b"SURFACE_OF_LINEAR_EXTRUSION" | b"SURFACE_OF_REVOLUTION" | b"B_SPLINE_CURVE_WITH_KNOTS" | b"B_SPLINE_SURFACE_WITH_KNOTS" | b"TRIMMED_CURVE"
            | b"PCURVE" | b"SURFACE_CURVE" | b"SEAM_CURVE" | b"DEFINITIONAL_REPRESENTATION"
            | b"COLOUR_RGB" | b"FILL_AREA_STYLE" | b"FILL_AREA_STYLE_COLOUR" | b"SURFACE_STYLE_FILL_AREA" | b"SURFACE_STYLE_USAGE" | b"SURFACE_SIDE_STYLE"
            | b"PRESENTATION_STYLE_ASSIGNMENT" | b"CURVE_STYLE" | b"DRAUGHTING_PRE_DEFINED_CURVE_FONT" | b"DRAUGHTING_PRE_DEFINED_COLOUR"
    )
}

impl File<'_> {
    fn slot(&self, id: u32) -> Option<usize> {
        let i = *self.idx.get(id as usize).or_else(|| self.sparse.get(&id))?;
        (i != u32::MAX).then_some(i as usize)
    }
    pub fn get(&self, id: u32) -> Option<&Ent> { self.slot(id).map(|i| self.at(i)) }
    fn at(&self, i: usize) -> &Ent { self.ents[i].get_or_init(|| Box::new(self.read(i))) }
    fn read(&self, i: usize) -> Ent {
        let (span, _) = self.spans[i];
        let mut words = self.words.borrow_mut();
        let mut p = P { s: &self.src[..span[1] as usize], i: span[0] as usize, words: &mut words };
        // Checked when the file was opened.
        p.entity().expect("STEP: an entity that was in order").1
    }
    /// The bytes an entity takes up in the text, with its number.
    pub(crate) fn span(&self, id: u32) -> Option<std::ops::Range<usize>> { self.slot(id).map(|i| { let [a, b] = self.spans[i].0; a as usize..b as usize }) }
    /// The text of an entity after its number, without spaces, comments and what strings say.
    pub(crate) fn pieces(&self, id: u32, mut out: impl FnMut(Piece)) {
        let Some(span) = self.span(id) else { return };
        let s = &self.src[..span.end];
        let mut p = P { s, i: span.start + 1, words: &mut Words::default() };
        while p.i < s.len() && p.s[p.i] != b'=' { p.i += 1; }
        let mut from = p.i;
        while p.i < s.len() {
            let c = s[p.i];
            if !(matches!(c, b'\'' | b'"' | b'#') || c.is_ascii_whitespace() || s[p.i..].starts_with(b"/*")) {
                p.i += 1;
                continue;
            }
            if from < p.i { out(Piece::Text(&s[from..p.i])); }
            match c {
                b'\'' | b'"' => {
                    let _ = p.skim();
                    out(Piece::Text(b"'"));
                }
                b'#' => {
                    p.i += 1;
                    if let Ok(r) = p.uint() { out(Piece::Ref(r)); }
                }
                _ => p.ws(),
            }
            from = p.i;
        }
        if from < p.i { out(Piece::Text(&s[from..p.i])); }
    }
    fn slots(&self) -> impl Iterator<Item = (u32, usize)> + '_ {
        self.idx.iter().enumerate().filter(|(_, slot)| **slot != u32::MAX)
            .map(|(id, &slot)| (id as u32, slot as usize))
            .chain(self.sparse.iter().map(|(&id, &slot)| (id, slot as usize)))
    }
    /// Visit entities by numeric id without looking each id up a second time.
    pub fn records(&self) -> impl Iterator<Item = &Ent> + '_ { self.slots().map(|(_, i)| self.at(i)) }
    /// Every entity by its number, but those that are mere shape: they are found from the others.
    pub(crate) fn numbered(&self) -> impl Iterator<Item = (u32, &Ent)> + '_ {
        self.slots().filter(|x| !self.spans[x.1].1).map(|(id, i)| (id, self.at(i)))
    }
    pub fn ids(&self) -> impl Iterator<Item = u32> + '_ { self.slots().map(|x| x.0) }
}

pub(crate) enum Piece<'a> {
    Ref(u32),
    Text(&'a [u8]),
}

/// The names and flags met so far.
struct Words {
    recent: [Option<Rc<str>>; 64],
    all: std::collections::HashMap<Box<[u8]>, Rc<str>>,
}

impl Default for Words {
    fn default() -> Words { Words { recent: std::array::from_fn(|_| None), all: Default::default() } }
}

struct P<'a, 'w> {
    s: &'a [u8],
    i: usize,
    words: &'w mut Words,
}

impl P<'_, '_> {
    fn ws(&mut self) {
        loop {
            while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
                self.i += 1;
            }
            if self.s.get(self.i..).is_some_and(|r| r.starts_with(b"/*")) {
                match find(&self.s[self.i + 2..], b"*/") {
                    Some(k) => self.i += k + 4,
                    None => self.i = self.s.len(),
                }
            } else {
                return;
            }
        }
    }
    fn peek(&mut self) -> u8 {
        self.ws();
        *self.s.get(self.i).unwrap_or(&0)
    }
    fn eat(&mut self, c: u8) -> Result<(), String> {
        if self.peek() == c {
            self.i += 1;
            Ok(())
        } else {
            Err(format!("STEP: expected '{}' at byte {}", c as char, self.i))
        }
    }
    fn name(&mut self) -> std::ops::Range<usize> {
        self.ws();
        let a = self.i;
        while self.i < self.s.len() && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_' || self.s[self.i] == b'-') {
            self.i += 1;
        }
        a..self.i
    }
    fn ident(&mut self) -> Rc<str> {
        let of = self.name();
        self.intern(of)
    }
    fn intern(&mut self, of: std::ops::Range<usize>) -> Rc<str> {
        let k = &self.s[of];
        // Most files repeat a small vocabulary of entity names and flags.
        let slot = (k.len() * 7 + k.first().copied().unwrap_or(0) as usize) & 63;
        if let Some(r) = &self.words.recent[slot] {
            if r.as_bytes() == k { return r.clone(); }
        }
        let known = self.words.all.get(k).cloned();
        let r = known.unwrap_or_else(|| {
            let r: Rc<str> = Rc::from(String::from_utf8_lossy(k).as_ref());
            self.words.all.insert(k.into(), r.clone());
            r
        });
        self.words.recent[slot] = Some(r.clone());
        r
    }
    fn flag(&mut self) -> std::ops::Range<usize> {
        self.i += 1;
        let a = self.i;
        while self.i < self.s.len() && self.s[self.i] != b'.' {
            self.i += 1;
        }
        self.i += 1;
        a..self.i - 1
    }
    /// The text of a number.
    fn digits(&mut self) -> &str {
        let a = self.i;
        self.i += 1;
        while self.i < self.s.len() && matches!(self.s[self.i], b'0'..=b'9' | b'.' | b'e' | b'E' | b'-' | b'+') {
            self.i += 1;
        }
        std::str::from_utf8(&self.s[a..self.i]).unwrap().trim_end_matches('.')
    }
    /// Goes over a value as `val` does and refuses the same, without keeping it.
    fn skim(&mut self) -> Result<(), String> {
        match self.peek() {
            b'#' => {
                self.i += 1;
                self.uint().map(drop)
            }
            b'\'' => loop {
                self.i += 1;
                match self.s.get(self.i) {
                    None => return Err("STEP: unterminated string".into()),
                    Some(b'\'') if self.s.get(self.i + 1) == Some(&b'\'') => self.i += 1,
                    Some(b'\'') => {
                        self.i += 1;
                        return Ok(());
                    }
                    _ => {}
                }
            },
            b'.' => {
                self.flag();
                Ok(())
            }
            b'(' => self.skim_list(),
            c if c == b'-' || c == b'+' || c.is_ascii_digit() => {
                let t = self.digits();
                if plain(t.as_bytes()) { Ok(()) } else { number(t).map(drop) }
            }
            c if c.is_ascii_alphabetic() => {
                self.name();
                self.skim_list()
            }
            _ => self.val().map(drop),
        }
    }
    fn skim_list(&mut self) -> Result<(), String> {
        self.eat(b'(')?;
        if self.peek() == b')' {
            self.i += 1;
            return Ok(());
        }
        loop {
            self.skim()?;
            match self.peek() {
                b',' => self.i += 1,
                b')' => {
                    self.i += 1;
                    return Ok(());
                }
                c => return Err(self.neither(c)),
            }
        }
    }
    fn neither(&self, c: u8) -> String { format!("STEP: expected ',' or ')' got '{}' at byte {}", c as char, self.i) }
    /// An entity from its number to its semicolon.
    fn entity(&mut self) -> Result<(u32, Ent), String> {
        let id = self.number()?;
        let ent = if self.peek() == b'(' {
            self.i += 1;
            let mut parts = Vec::new();
            while self.peek() != b')' {
                let n = self.ident();
                if n.is_empty() {
                    return Err(format!("STEP: bad complex entity #{id}"));
                }
                parts.push((n, self.list()?));
            }
            self.i += 1;
            if parts.is_empty() {
                return Err(format!("STEP: bad complex entity #{id}"));
            }
            let (name, args) = parts.remove(0);
            Ent { name, args, more: parts }
        } else {
            let name = self.ident();
            Ent { name, args: self.list()?, more: Vec::new() }
        };
        self.eat(b';')?;
        Ok((id, ent))
    }
    /// Goes over an entity as `entity` does; whether it is mere shape.
    fn skim_entity(&mut self) -> Result<(u32, bool), String> {
        let id = self.number()?;
        let shape = if self.peek() == b'(' {
            self.i += 1;
            let (mut parts, mut shape) = (0, false);
            while self.peek() != b')' {
                let of = self.name();
                if of.is_empty() {
                    return Err(format!("STEP: bad complex entity #{id}"));
                }
                shape |= matches!(&self.s[of], b"BOUNDED_CURVE" | b"BOUNDED_SURFACE");
                self.skim_list()?;
                parts += 1;
            }
            self.i += 1;
            if parts == 0 {
                return Err(format!("STEP: bad complex entity #{id}"));
            }
            shape
        } else {
            let of = self.name();
            let shape = shape_only(&self.s[of]);
            self.skim_list()?;
            shape
        };
        self.eat(b';')?;
        Ok((id, shape))
    }
    fn number(&mut self) -> Result<u32, String> {
        self.i += 1;
        let id = self.uint()?;
        self.eat(b'=')?;
        Ok(id)
    }
    fn uint(&mut self) -> Result<u32, String> {
        let start = self.i;
        let mut v: u32 = 0;
        while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
            v = v.checked_mul(10)
                .and_then(|n| n.checked_add((self.s[self.i] - b'0') as u32))
                .ok_or_else(|| format!("STEP: entity number too large at byte {start}"))?;
            self.i += 1;
        }
        if start == self.i {
            return Err(format!("STEP: missing entity number at byte {start}"));
        }
        Ok(v)
    }
    fn val(&mut self) -> Result<Val, String> {
        match self.peek() {
            b'#' => {
                self.i += 1;
                Ok(Val::Ref(self.uint()?))
            }
            b'\'' => {
                self.i += 1;
                let mut out = Vec::new();
                loop {
                    match self.s.get(self.i) {
                        None => return Err("STEP: unterminated string".into()),
                        Some(b'\'') => {
                            if self.s.get(self.i + 1) == Some(&b'\'') {
                                out.push(b'\'');
                                self.i += 2;
                            } else {
                                self.i += 1;
                                break;
                            }
                        }
                        Some(&c) => {
                            out.push(c);
                            self.i += 1;
                        }
                    }
                }
                Ok(Val::Str(if out.is_empty() { String::new() } else { String::from_utf8_lossy(&out).into_owned() }))
            }
            b'.' => {
                let of = self.flag();
                Ok(Val::Enum(self.intern(of)))
            }
            b'(' => Ok(Val::List(self.list()?)),
            b'$' => {
                self.i += 1;
                Ok(Val::Null)
            }
            b'*' => {
                self.i += 1;
                Ok(Val::Derived)
            }
            b'"' => {
                self.i += 1;
                while self.i < self.s.len() && self.s[self.i] != b'"' {
                    self.i += 1;
                }
                self.i += 1;
                Ok(Val::Null)
            }
            c if c == b'-' || c == b'+' || c.is_ascii_digit() => number(self.digits()).map(Val::Num),
            c if c.is_ascii_alphabetic() => {
                let n = self.ident();
                let args = self.list()?;
                Ok(Val::Typed(n, args))
            }
            c => Err(format!("STEP: unexpected '{}' at byte {}", c as char, self.i)),
        }
    }
    fn list(&mut self) -> Result<Vec<Val>, String> {
        self.eat(b'(')?;
        let mut out = Vec::new();
        if self.peek() == b')' {
            self.i += 1;
            return Ok(out);
        }
        loop {
            out.push(self.val()?);
            match self.peek() {
                b',' => self.i += 1,
                b')' => {
                    self.i += 1;
                    return Ok(out);
                }
                c => return Err(self.neither(c)),
            }
        }
    }
}

fn number(t: &str) -> Result<f64, String> { t.parse().map_err(|_| format!("STEP: bad number '{t}'")) }

/// Whether this is surely a number, without working out which.
fn plain(t: &[u8]) -> bool {
    let t = t.strip_prefix(b"-").or(t.strip_prefix(b"+")).unwrap_or(t);
    let digits = |t: &[u8]| t.iter().take_while(|c| c.is_ascii_digit()).count();
    let whole = digits(t);
    let t = &t[whole..];
    let t = t.strip_prefix(b".").map_or(t, |t| &t[digits(t)..]);
    let Some(t) = t.strip_prefix(b"E").or(t.strip_prefix(b"e")) else { return whole > 0 && t.is_empty() };
    let t = t.strip_prefix(b"-").or(t.strip_prefix(b"+")).unwrap_or(t);
    whole > 0 && !t.is_empty() && digits(t) == t.len()
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    h.windows(n.len()).position(|w| w == n)
}

/// Where the entities of the next data section start: after DATA; or DATA('name',('schema'));
/// outside strings and comments.
fn section(src: &[u8], from: usize) -> Option<usize> {
    let string = |mut i: usize| {
        i += 1;
        while i < src.len() && src[i] != b'\'' {
            i += 1;
        }
        i + 1
    };
    let mut i = from;
    while i < src.len() {
        match src[i] {
            b'\'' => i = string(i),
            b'/' if src[i..].starts_with(b"/*") => i += 4 + find(&src[i + 2..], b"*/")?,
            c if c.is_ascii_alphanumeric() || c == b'_' => {
                let a = i;
                while i < src.len() && (src[i].is_ascii_alphanumeric() || src[i] == b'_') {
                    i += 1;
                }
                if &src[a..i] == b"DATA" {
                    while i < src.len() && src[i] != b';' {
                        i = if src[i] == b'\'' { string(i) } else { i + 1 };
                    }
                    return (i < src.len()).then_some(i + 1);
                }
            }
            _ => i += 1,
        }
    }
    None
}

pub fn parse(src: &[u8]) -> Result<File<'_>, String> {
    // A header with a quote left open is no reason to give the data up.
    let start = section(src, 0).or_else(|| find(src, b"DATA;").map(|i| i + 5)).ok_or("STEP: no DATA section")?;
    let own = find(&src[..start], SYSTEM.as_bytes()).is_some();
    let mut words = Words::default();
    let mut p = P { s: src, i: start, words: &mut words };
    // A fixed split preserves numeric iteration order even for forward references.
    // Keep the dense index proportional to input size, independent of the largest id.
    let dense_limit = (src.len() / 8).max(256);
    let mut sparse = BTreeMap::new();
    let mut idx: Vec<u32> = Vec::new();
    let mut spans = Vec::with_capacity(src.len() / 64);
    loop {
        match p.peek() {
            b'#' => {
                let from = p.i as u32;
                let (id, shape) = p.skim_entity()?;
                let slot = if (id as usize) < dense_limit {
                    if idx.len() <= id as usize {
                        idx.resize(id as usize + 1, u32::MAX);
                    }
                    &mut idx[id as usize]
                } else {
                    sparse.entry(id).or_insert(u32::MAX)
                };
                if *slot != u32::MAX {
                    return Err(format!("STEP: duplicate entity #{id}"));
                }
                *slot = spans.len() as u32;
                spans.push(([from, p.i as u32], shape));
            }
            0 => break,
            _ => {
                let of = p.name();
                let w = String::from_utf8_lossy(&src[of]);
                if w == "ENDSEC" {
                    match section(src, p.i) {
                        Some(i) => p.i = i,
                        None => break,
                    }
                    continue;
                }
                return Err(format!("STEP: unexpected '{w}' at byte {}", p.i));
            }
        }
    }
    Ok(File { src, idx, sparse, ents: spans.iter().map(|_| OnceCell::new()).collect(), spans, words: words.into(), own })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Going over a text and reading it refuse the same, and end in the same place.
    #[test]
    fn skimming_agrees_with_reading() {
        let good = b"#12=( A_B(1,-2.5E-3,.T.,'it''s',(#3,#4),$,*) C(X(1.),\"0F\",/* no */+.5,()) ) ;";
        let odd = b"()'.,#$*\"/;=+-eE0. A";
        let mut seed = 7u64;
        let mut next = |n: usize| { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; (seed % n as u64) as usize };
        let mut fine = 0;
        for k in 0..60_000 {
            let mut t = good.to_vec();
            for _ in 0..k % 4 {
                let i = next(t.len());
                match next(3) { 0 => { t.remove(i); } 1 => t.insert(i, odd[next(odd.len())]), _ => t[i] = odd[next(odd.len())] }
            }
            let (mut a, mut b) = (Words::default(), Words::default());
            let mut read = P { s: &t, i: 0, words: &mut a };
            let mut skim = P { s: &t, i: 0, words: &mut b };
            let (r, s) = (read.entity().map(|x| x.0), skim.skim_entity().map(|x| x.0));
            assert_eq!(r, s, "{}", String::from_utf8_lossy(&t));
            assert!(r.is_err() || read.i == skim.i);
            fine += usize::from(r.is_ok());
        }
        assert!(fine > 15_000, "{fine}");
    }

    #[test]
    fn the_pieces_of_an_entity() {
        let f = parse(b"DATA;#1 = A('#7', (#2,B(#3)),/* #8 */#2,\"#9\");#2=C();ENDSEC;").unwrap();
        let mut all = String::new();
        f.pieces(1, |p| match p {
            Piece::Ref(r) => all += &format!("<{r}>"),
            Piece::Text(t) => all += std::str::from_utf8(t).unwrap(),
        });
        assert_eq!(all, "=A(',(<2>,B(<3>)),<2>,');");
    }
}
