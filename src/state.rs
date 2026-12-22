//! The state of a computation between two steps, in a file, so that a long run can be continued.
use std::{
    collections::BTreeMap,
    fs::{File, rename},
    io::{BufReader, BufWriter, Error, ErrorKind, Read, Result, Write},
    path::Path,
};

use crate::{
    lift::Table,
    matrix::Int,
    table::{Cell, Cells},
};

const MAGIC: &[u8; 8] = b"algnov 1";

/// What the step s + 1 needs from the steps up to s.
pub struct State {
    pub s: usize,
    pub cells: Cells,
    /// By the degree: which basis elements of C_s are not targets of cancelled pairs.
    pub free: Vec<Vec<bool>>,
    /// The lift of d_s.
    pub table: Table,
}

/// Write the state for the run with the given numbers. The old file is replaced only at the end.
pub fn save(
    path: &Path,
    run: &[usize],
    s: usize,
    cells: &Cells,
    free: &[Vec<bool>],
    table: &Table,
) -> Result<()> {
    let new = path.with_added_extension("new");
    let mut out = BufWriter::with_capacity(1 << 20, File::create(&new)?);
    out.write_all(MAGIC)?;
    let mut numbers = run.to_vec();
    numbers.extend([s, cells.len()]);
    for (&(s, t, k), c) in cells {
        numbers.extend([s, t, k, c.basis.try_into().unwrap(), c.d1.try_into().unwrap()]);
        for map in [&c.sources, &c.targets] {
            numbers.push(map.len());
            numbers.extend(map.iter().flat_map(|(&r, &n)| [r, n]));
        }
    }
    for n in numbers {
        write_number(&mut out, n)?;
    }
    for free in free {
        write_number(&mut out, free.len())?;
        out.write_all(&free.iter().map(|&f| f as u8).collect::<Vec<_>>())?;
    }
    for part in table {
        write_number(&mut out, part.len())?;
        for part in part.chunks(1 << 16) {
            out.write_all(&part.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<_>>())?;
        }
    }
    out.write_all(MAGIC)?;
    out.into_inner()?.sync_all()?;
    rename(new, path)
}

/// Read the state, which must be from a run with the same numbers. `None` if there is no file.
pub fn load(path: &Path, run: &[usize], degrees: usize) -> Result<Option<State>> {
    let file = match File::open(path) {
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
        file => file?,
    };
    let wrong = |what| Error::new(ErrorKind::InvalidData, format!("{}: {what}", path.display()));
    let mut input = BufReader::with_capacity(1 << 20, file);
    let mut magic = [0; 8];
    input.read_exact(&mut magic)?;
    if &magic != MAGIC {
        return Err(wrong("not a state of this program"));
    }
    for &n in run {
        if read_number(&mut input)? != n {
            return Err(wrong("the state of a run with other numbers"));
        }
    }
    let s = read_number(&mut input)?;
    let mut cells = Cells::new();
    for _ in 0..read_number(&mut input)? {
        let mut next = || read_number(&mut input);
        let place = (next()?, next()?, next()?);
        let (basis, d1) = (next()? as i64, next()? as i64);
        let mut maps = [BTreeMap::new(), BTreeMap::new()];
        for map in &mut maps {
            for _ in 0..next()? {
                map.insert(next()?, next()?);
            }
        }
        let [sources, targets] = maps;
        cells.insert(place, Cell { basis, d1, sources, targets });
    }
    let mut free = vec![];
    for _ in 0..degrees {
        let mut bytes = vec![0; read_number(&mut input)?];
        input.read_exact(&mut bytes)?;
        free.push(bytes.into_iter().map(|b| b != 0).collect());
    }
    let mut table = vec![];
    for _ in 0..degrees {
        let mut part = vec![0 as Int; read_number(&mut input)?];
        let mut bytes = vec![0; size_of::<Int>() << 16];
        for part in part.chunks_mut(1 << 16) {
            let bytes = &mut bytes[..size_of_val(part)];
            input.read_exact(bytes)?;
            for (v, b) in part.iter_mut().zip(bytes.as_chunks().0) {
                *v = Int::from_le_bytes(*b);
            }
        }
        table.push(part);
    }
    input.read_exact(&mut magic)?;
    if &magic != MAGIC {
        return Err(wrong("the file is damaged"));
    }
    Ok(Some(State { s, cells, free, table }))
}

fn write_number(out: &mut impl Write, n: usize) -> Result<()> {
    out.write_all(&(n as u64).to_le_bytes())
}

fn read_number(input: &mut impl Read) -> Result<usize> {
    let mut bytes = [0; 8];
    input.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes) as usize)
}
