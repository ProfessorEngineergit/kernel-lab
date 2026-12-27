//! ISO 10303-21 (STEP physical file) reader: entity table with parsed parameters.
//!
//! Only the DATA section is read. Values are kept as a small tree; references are entity ids.
//! Entity names and enumeration values are shared per file (one allocation per distinct name).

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

pub struct File {
    idx: Vec<u32>,
    sparse: BTreeMap<u32, u32>,
    pub ents: Vec<Ent>,
    /// Written by this kernel: how well its solids close was judged when they were made.
    pub own: bool,
}

/// The originating system in the header of the files this kernel writes.
pub(crate) const SYSTEM: &str = "'bzk','bzk',''";

impl File {
    pub fn get(&self, id: u32) -> Option<&Ent> {
        let i = *self.idx.get(id as usize).or_else(|| self.sparse.get(&id))?;
        if i == u32::MAX { None } else { Some(&self.ents[i as usize]) }
    }
    /// Visit entities by numeric id without looking each id up a second time.
    pub fn records(&self) -> impl Iterator<Item = &Ent> + '_ {
        self.numbered().map(|(_, e)| e)
    }
    pub(crate) fn numbered(&self) -> impl Iterator<Item = (u32, &Ent)> + '_ {
        self.idx.iter().enumerate().filter(|(_, slot)| **slot != u32::MAX)
            .map(|(id, &slot)| (id as u32, slot))
            .chain(self.sparse.iter().map(|(&id, &slot)| (id, slot)))
            .map(|(id, slot)| (id, &self.ents[slot as usize]))
    }
    pub fn ids(&self) -> impl Iterator<Item = u32> + '_ {
        self.idx.iter().enumerate().filter(|(_, i)| **i != u32::MAX).map(|(id, _)| id as u32)
            .chain(self.sparse.keys().copied())
    }
}

struct P<'a> {
    s: &'a [u8],
    i: usize,
    recent: [Option<Rc<str>>; 64],
    names: std::collections::HashMap<&'a [u8], Rc<str>>,
}

impl<'a> P<'a> {
    fn ws(&mut self) {
        loop {
            while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
                self.i += 1;
            }
            if self.s[self.i..].starts_with(b"/*") {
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
    fn ident(&mut self) -> Rc<str> {
        self.ws();
        let a = self.i;
        while self.i < self.s.len() && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_' || self.s[self.i] == b'-') {
            self.i += 1;
        }
        self.intern(a, self.i)
    }
    fn intern(&mut self, a: usize, b: usize) -> Rc<str> {
        let k: &'a [u8] = &self.s[a..b];
        // Most files repeat a small vocabulary of entity names and flags.
        let slot = (k.len() * 7 + k.first().copied().unwrap_or(0) as usize) & 63;
        if let Some(r) = &self.recent[slot] {
            if r.as_bytes() == k { return r.clone(); }
        }
        let r = self.names.entry(k).or_insert_with(|| Rc::from(String::from_utf8_lossy(k).as_ref()));
        self.recent[slot] = Some(r.clone());
        r.clone()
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
                self.i += 1;
                let a = self.i;
                while self.i < self.s.len() && self.s[self.i] != b'.' {
                    self.i += 1;
                }
                let e = self.intern(a, self.i);
                self.i += 1;
                Ok(Val::Enum(e))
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
            c if c == b'-' || c == b'+' || c.is_ascii_digit() => {
                let a = self.i;
                self.i += 1;
                while self.i < self.s.len() && matches!(self.s[self.i], b'0'..=b'9' | b'.' | b'e' | b'E' | b'-' | b'+') {
                    self.i += 1;
                }
                let t = std::str::from_utf8(&self.s[a..self.i]).unwrap();
                let t = t.trim_end_matches('.');
                t.parse::<f64>().map(Val::Num).map_err(|_| format!("STEP: bad number '{t}'"))
            }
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
                c => return Err(format!("STEP: expected ',' or ')' got '{}' at byte {}", c as char, self.i)),
            }
        }
    }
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

pub fn parse(src: &[u8]) -> Result<File, String> {
    // A header with a quote left open is no reason to give the data up.
    let start = section(src, 0).or_else(|| find(src, b"DATA;").map(|i| i + 5)).ok_or("STEP: no DATA section")?;
    let own = find(&src[..start], SYSTEM.as_bytes()).is_some();
    let mut p = P { s: src, i: start, recent: std::array::from_fn(|_| None), names: Default::default() };
    // A fixed split preserves numeric iteration order even for forward references.
    // Keep the dense index proportional to input size, independent of the largest id.
    let dense_limit = (src.len() / 8).max(256);
    let mut sparse = BTreeMap::new();
    let mut idx: Vec<u32> = Vec::new();
    let mut ents = Vec::with_capacity(src.len() / 64);
    loop {
        match p.peek() {
            b'#' => {
                p.i += 1;
                let id = p.uint()?;
                p.eat(b'=')?;
                let ent = if p.peek() == b'(' {
                    p.i += 1;
                    let mut parts = Vec::new();
                    while p.peek() != b')' {
                        let n = p.ident();
                        if n.is_empty() {
                            return Err(format!("STEP: bad complex entity #{id}"));
                        }
                        let a = p.list()?;
                        parts.push((n, a));
                    }
                    p.i += 1;
                    if parts.is_empty() {
                        return Err(format!("STEP: bad complex entity #{id}"));
                    }
                    let (name, args) = parts.remove(0);
                    Ent { name, args, more: parts }
                } else {
                    let name = p.ident();
                    let args = p.list()?;
                    Ent { name, args, more: Vec::new() }
                };
                p.eat(b';')?;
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
                *slot = ents.len() as u32;
                ents.push(ent);
            }
            0 => break,
            _ => {
                let w = p.ident();
                if &*w == "ENDSEC" {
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
    Ok(File { idx, sparse, ents, own })
}
