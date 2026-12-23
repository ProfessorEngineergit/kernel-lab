//! IGES 5.3 (fixed 80-column ASCII form) reader: global section, directory and parameters.
//!
//! An entity is known by the sequence number of its first directory line. Its parameters are kept
//! as a flat list, as the format has them; what they mean depends on the entity type.

use crate::fxhash::FxMap;

#[derive(Clone, Debug, PartialEq)]
pub enum Item {
    Num(f64),
    Str(String),
    /// Left out: the default holds.
    Null,
}

#[derive(Debug)]
pub struct Entity {
    pub kind: u32,
    pub form: i32,
    /// Directory number of the transformation (0: none).
    pub transform: u32,
    /// Subordinate switch: 1 and 3 mark a part of another entity.
    pub part_of: u8,
    pub blank: bool,
    /// The parameters after the type number.
    pub args: Vec<Item>,
}

impl Entity {
    pub fn num(&self, i: usize) -> Result<f64, String> {
        match self.args.get(i) {
            Some(Item::Num(x)) if x.is_finite() => Ok(*x),
            _ => Err(format!("IGES: entity {} without parameter {}", self.kind, i + 1)),
        }
    }
    pub fn num_or(&self, i: usize, default: f64) -> Result<f64, String> {
        match self.args.get(i) {
            None | Some(Item::Null) => Ok(default),
            _ => self.num(i),
        }
    }
    pub fn int(&self, i: usize) -> Result<i64, String> {
        let x = self.num(i)?;
        if x.fract() == 0.0 && x.abs() < 1e15 { Ok(x as i64) } else { Err(format!("IGES: entity {} parameter {} is no integer", self.kind, i + 1)) }
    }
    /// A count of things that follow; never more than there are parameters.
    pub fn count(&self, i: usize) -> Result<usize, String> {
        let n = self.int(i)?;
        if n >= 0 && n as usize <= self.args.len() { Ok(n as usize) } else { Err(format!("IGES: entity {} has a wrong count", self.kind)) }
    }
    /// A pointer to another entity; 0 where there is none.
    pub fn at(&self, i: usize) -> Result<u32, String> {
        let n = match self.args.get(i) {
            None | Some(Item::Null) => 0,
            _ => self.int(i)?,
        };
        u32::try_from(n.abs()).map_err(|_| "IGES: bad pointer".to_string())
    }
    pub fn nums(&self, i: usize, n: usize) -> Result<Vec<f64>, String> { (i..i + n).map(|k| self.num(k)).collect() }
    pub fn p3(&self, i: usize) -> Result<[f64; 3], String> { Ok([self.num(i)?, self.num(i + 1)?, self.num(i + 2)?]) }
}

pub struct File {
    pub ents: FxMap<u32, Entity>,
    /// Directory numbers in file order.
    pub order: Vec<u32>,
    /// Millimetres per unit of the coordinates.
    pub unit: f64,
    /// The file's resolution in millimetres, if it gives a useful one.
    pub tol: Option<f64>,
}

/// Free-format items between delimiters: numbers, Hollerith strings (nHtext), nothing.
struct Items<'a> {
    s: &'a [u8],
    i: usize,
    comma: u8,
    end: u8,
}

impl Items<'_> {
    /// The next item, and whether the record ends after it.
    fn next(&mut self) -> Result<(Item, bool), String> {
        while self.s.get(self.i).is_some_and(|c| c.is_ascii_whitespace()) {
            self.i += 1;
        }
        let start = self.i;
        while self.s.get(self.i).is_some_and(u8::is_ascii_digit) {
            self.i += 1;
        }
        if self.i > start && self.s.get(self.i) == Some(&b'H') {
            let n: usize = std::str::from_utf8(&self.s[start..self.i]).ok().and_then(|t| t.parse().ok()).ok_or("IGES: bad string length")?;
            let from = self.i + 1;
            let to = from.checked_add(n).filter(|&e| e <= self.s.len()).ok_or("IGES: string runs past its record")?;
            self.i = to;
            let text = String::from_utf8_lossy(&self.s[from..to]).into_owned();
            return Ok((Item::Str(text), self.close()?));
        }
        while self.s.get(self.i).is_some_and(|&c| c != self.comma && c != self.end) {
            self.i += 1;
        }
        let raw: String = self.s[start..self.i].iter().filter(|c| !c.is_ascii_whitespace()).map(|&c| c as char).collect();
        let last = self.close()?;
        if raw.is_empty() {
            return Ok((Item::Null, last));
        }
        // Double precision is written with a D.
        let x: Result<f64, _> = raw.replace(['D', 'd'], "E").parse();
        Ok((x.map_or(Item::Str(raw), Item::Num), last))
    }
    fn close(&mut self) -> Result<bool, String> {
        while self.s.get(self.i).is_some_and(|c| c.is_ascii_whitespace()) {
            self.i += 1;
        }
        let c = self.s.get(self.i).copied();
        self.i += 1;
        match c {
            Some(c) if c == self.comma => Ok(false),
            Some(c) if c == self.end => Ok(true),
            // The last record of a cut-off section.
            None => Ok(true),
            Some(c) => Err(format!("IGES: expected a delimiter, found '{}'", c as char)),
        }
    }
    fn all(&mut self) -> Result<Vec<Item>, String> {
        let mut out = Vec::new();
        loop {
            let (x, last) = self.next()?;
            out.push(x);
            if last {
                return Ok(out);
            }
        }
    }
}

/// The parameter and record delimiters: the first two global parameters, themselves optional.
fn delimiters(g: &[u8]) -> (u8, u8, usize) {
    let one = |i: usize| (g.get(i..i + 2) == Some(b"1H")).then(|| g.get(i + 2).copied()).flatten();
    let mut i = 0;
    let comma = match one(0) {
        Some(c) => {
            i = 3;
            c
        }
        None => b',',
    };
    if g.get(i) == Some(&comma) {
        i += 1;
    }
    let end = match one(i) {
        Some(c) => {
            i += 3;
            c
        }
        None => b';',
    };
    if g.get(i) == Some(&comma) {
        i += 1;
    }
    (comma, end, i)
}

fn unit(flag: Option<&Item>, name: Option<&Item>) -> Result<f64, String> {
    let n = match flag {
        Some(Item::Num(x)) => *x as i64,
        _ => 1,
    };
    Ok(match n {
        1 => 25.4,
        2 => 1.0,
        3 => match name {
            Some(Item::Str(s)) => match s.trim().to_ascii_uppercase().as_str() {
                "IN" | "INCH" => 25.4,
                "MM" => 1.0,
                "FT" => 304.8,
                "MI" => 1_609_344.0,
                "M" => 1000.0,
                "KM" => 1e6,
                "MIL" => 0.0254,
                "UM" => 1e-3,
                "CM" => 10.0,
                "UIN" => 2.54e-5,
                s => return Err(format!("IGES: unknown unit {s}")),
            },
            _ => return Err("IGES: unit without a name".into()),
        },
        4 => 304.8,
        5 => 1_609_344.0,
        6 => 1000.0,
        7 => 1e6,
        8 => 0.0254,
        9 => 1e-3,
        10 => 10.0,
        11 => 2.54e-5,
        _ => return Err("IGES: unknown unit flag".into()),
    })
}

pub fn parse(src: &[u8]) -> Result<File, String> {
    let (mut global, mut dirs, mut params) = (Vec::new(), Vec::<[u8; 80]>::new(), Vec::<[u8; 80]>::new());
    for line in src.split(|&c| c == b'\n' || c == b'\r').filter(|l| !l.is_empty()) {
        if line.len() < 73 {
            // Blank lines and a cut-off end.
            if line.iter().all(|c| c.is_ascii_whitespace()) { continue }
            return Err("IGES: line without a section letter (not the fixed format)".into());
        }
        let mut l = [b' '; 80];
        let n = line.len().min(80);
        l[..n].copy_from_slice(&line[..n]);
        match l[72] {
            b'S' => {}
            b'G' => global.extend_from_slice(&l[..72]),
            b'D' => dirs.push(l),
            b'P' => params.push(l),
            b'T' => break,
            b'B' | b'C' => return Err("IGES: binary or compressed form unsupported".into()),
            _ => return Err("IGES: unknown section".into()),
        }
    }
    if global.is_empty() || dirs.is_empty() {
        return Err("IGES: no global section or directory".into());
    }
    let (comma, end, i) = delimiters(&global);
    let g = Items { s: &global, i, comma, end }.all()?;
    // The list starts at the third parameter.
    let at = |k: usize| g.get(k - 3);
    let number = |k: usize| match at(k) { Some(Item::Num(x)) => Some(*x), _ => None };
    let scale = number(13).filter(|s| *s > 0.0 && s.is_finite()).unwrap_or(1.0);
    let unit = unit(at(14), at(15))? / scale;
    let tol = number(19).map(|x| x * unit).filter(|x| *x > 0.0 && x.is_finite());

    let field = |l: &[u8; 80], k: usize| -> Result<i64, String> {
        let t = std::str::from_utf8(&l[8 * k..8 * k + 8]).map_err(|_| "IGES: bad directory entry")?.trim();
        if t.is_empty() { Ok(0) } else { t.parse().map_err(|_| format!("IGES: bad directory field '{t}'")) }
    };
    let mut ents = FxMap::default();
    let mut order = Vec::with_capacity(dirs.len() / 2);
    for (k, d) in dirs.chunks_exact(2).enumerate() {
        let id = 2 * k as u32 + 1;
        let kind = field(&d[0], 0)? as u32;
        let (first, lines) = (field(&d[0], 1)?, field(&d[1], 3)?);
        let status: Vec<u8> = d[0][64..72].iter().map(|&c| if c.is_ascii_digit() { c - b'0' } else { 0 }).collect();
        if kind == 0 {
            continue;
        }
        let from = usize::try_from(first - 1).ok().filter(|&f| f < params.len()).ok_or("IGES: parameters out of range")?;
        let to = (from + lines.max(1) as usize).min(params.len());
        let text: Vec<u8> = params[from..to].iter().flat_map(|l| l[..64].iter().copied()).collect();
        let mut args = Items { s: &text, i: 0, comma, end }.all()?;
        if args.first() != Some(&Item::Num(kind as f64)) {
            return Err(format!("IGES: the parameters of entity {id} are another entity's"));
        }
        args.remove(0);
        ents.insert(id, Entity {
            kind,
            form: field(&d[1], 4)? as i32,
            transform: field(&d[0], 6)?.unsigned_abs() as u32,
            part_of: status[3],
            blank: status[1] == 1,
            args,
        });
        order.push(id);
    }
    Ok(File { ents, order, unit, tol })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lines(text: &str, width: usize, letter: char) -> String {
        let c: Vec<char> = text.chars().collect();
        c.chunks(width).enumerate().map(|(i, l)| {
            let l: String = l.iter().collect();
            if letter == 'P' { format!("{l:<64}{:>8}P{:>7}\n", 1, i + 1) } else { format!("{l:<72}{letter}{:>7}\n", i + 1) }
        }).collect()
    }

    fn file(global: &str, record: &str) -> String {
        let p = lines(record, 64, 'P');
        let n = p.lines().count();
        let d = format!("{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}00010000D      1\n{:>8}{:>8}{:>8}{:>8}{:>8}{:>32}D      2\n", 110, 1, 0, 0, 0, 0, 3, 0, 110, 0, 0, n, 2, "");
        lines("start", 72, 'S') + &lines(global, 72, 'G') + &d + &p + &format!("{:<72}T      1\n", "S      1G      1D      2P      1")
    }

    #[test]
    fn delimiters_strings_and_units() {
        let std = "1H,,1H;,4Hpart,8Ha,b;file,3Hbzk,3H1.0,32,38,6,308,15,,1.,1,4HINCH,1,,13H20260101.0000,1.0D-3,;";
        let f = parse(file(std, "110,1.,-2.5E0,3.D+1,,0,\n5H,;,;1;".replace('\n', "").as_str()).as_bytes()).unwrap();
        let e = &f.ents[&1];
        assert_eq!((e.kind, e.form, e.transform, e.part_of), (110, 2, 3, 1));
        assert_eq!(e.args, [Item::Num(1.0), Item::Num(-2.5), Item::Num(30.0), Item::Null, Item::Num(0.0), Item::Str(",;,;1".into())]);
        assert!((f.unit - 25.4).abs() < 1e-12 && (f.tol.unwrap() - 0.0254).abs() < 1e-12);
        // Its own delimiters, millimetres at a model scale of one half.
        let own = "1H/1H//1H#/1Hp/1Hf/1Hb/1Hb/32/38/6/308/15//0.5/2/2HMM/1//1Hd/1E-3/#";
        let own = own.replacen("1H/1H//", "1H//", 1);
        let f = parse(file(&own, "110/1./2#").as_bytes()).unwrap();
        assert_eq!(f.ents[&1].args, [Item::Num(1.0), Item::Num(2.0)]);
        assert_eq!(f.unit, 2.0);
        // Both left out.
        let f = parse(file(",,1Hp,1Hf,1Hb,1Hb,32,38,6,308,15,,1.,6,1HM,1,,1Hd,1E-3,;", "110,1.;").as_bytes()).unwrap();
        assert_eq!(f.unit, 1000.0);
    }

    #[test]
    fn broken_records_are_refused() {
        let std = "1H,,1H;,1Hp,1Hf,1Hb,1Hb,32,38,6,308,15,,1.,2,2HMM,1,,1Hd,1E-3,;";
        assert!(parse(file(std, "110,99Hshort;").as_bytes()).is_err());
        assert!(parse(file(std, "112,1.;").as_bytes()).is_err());
        assert!(parse(b"no iges at all").is_err());
        assert!(parse(b"").is_err());
    }
}
