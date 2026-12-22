//! The whole computation: from a range of stems to the table of the spectral sequence.
use std::{
    collections::BTreeMap,
    io::Write,
    path::Path,
    time::{Duration, Instant},
};

use rayon::prelude::*;

use crate::{
    lift::{Context, Timings},
    matrix::Int,
    modi::ModI,
    mono::{Monomials, hazewinkel},
    state,
};

/// One tridegree with a nonzero E_2.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Row {
    pub s: usize,
    /// The motivic weight, which is half the internal degree.
    pub weight: usize,
    /// The power of I.
    pub k: usize,
    /// The dimension of E_2.
    pub e2: usize,
    /// For each r >= 2, how many d_r leave and arrive.
    pub sources: BTreeMap<usize, usize>,
    pub targets: BTreeMap<usize, usize>,
}

impl Row {
    pub fn stem(&self) -> usize {
        2 * self.weight - self.s
    }

    /// The Adams filtration.
    pub fn filtration(&self) -> usize {
        self.s + self.k
    }
}

/// What is known of one tridegree (s, t, k).
#[derive(Default)]
pub struct Cell {
    pub basis: i64,
    pub d1: i64,
    pub sources: BTreeMap<usize, usize>,
    pub targets: BTreeMap<usize, usize>,
}

pub type Cells = BTreeMap<(usize, usize, usize), Cell>;

/// The state is saved after a step if this time has passed since the last time.
const SAVE_AFTER: Duration = Duration::from_secs(if cfg!(test) { 0 } else { 60 });

/// The peak memory of this process, where the system tells it.
fn peak_memory() -> String {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    status.lines().find(|l| l.starts_with("VmHWM")).unwrap_or("").split_whitespace().skip(1).collect()
}

/// E_2 and all d_r with r <= `precision` in the stems up to `stem` and s <= `max_s`. Progress goes to
/// standard error if `verbose`. With `state` the run is continued from this file if it exists, and
/// saved there now and then.
pub fn compute(
    stem: usize,
    max_s: usize,
    precision: u32,
    verbose: bool,
    state: Option<&Path>,
) -> std::io::Result<Vec<Row>> {
    assert!((1..Int::BITS).contains(&precision), "the precision must be 1 to {}", Int::BITS - 1);
    let start = Instant::now();
    let run = [stem, max_s, precision as usize, Int::BITS as usize];
    let max = (stem + max_s) / 2;
    let monos = Monomials::new(max);
    let (q_in_l, l_in_q) = hazewinkel(&monos);
    let modi = ModI::new(&monos, max_s + 1);
    let total: usize = modi.generators.iter().map(Vec::len).sum();
    if verbose {
        eprintln!(
            "t <= {max}: {total} generators modulo I, {:.1} s, {}",
            start.elapsed().as_secs_f64(),
            peak_memory()
        );
    }
    let context = Context::new(&monos, &modi, &q_in_l, &l_in_q, precision);

    let mut cells = Cells::new();
    let mut done = 0;
    let mut previous = None;
    // Which basis elements of C_{s-1} are not targets of cancelled pairs.
    let mut free: Vec<Vec<bool>> = (0..=max).map(|t| vec![true; modi.chains[0].count[t]]).collect();
    if let Some(old) = state.map(|path| state::load(path, &run, max + 1)).transpose()?.flatten() {
        (done, cells, free, previous) = (old.s, old.cells, old.free, Some(old.table));
        if verbose {
            eprintln!("continued after s {done}");
        }
    }
    let mut saved = Instant::now();
    for s in done + 1..=max_s + 1 {
        let now = Instant::now();
        let mut clock = Timings::default();
        let d = context.lift(s, previous.as_ref(), &mut clock);
        let lifted = now.elapsed().as_secs_f64();
        let now = Instant::now();
        let mut rank = 0;
        let pages: Vec<_> = (0..max + 1)
            .into_par_iter()
            .rev()
            .with_max_len(1)
            .map(|t| {
                let page = context.page(s, t, &d, &free[t]);
                let top = t.max(40) + precision as usize;
                let pairs = context.differentials(&page, top);
                (page, pairs)
            })
            .collect();
        for (t, (page, pairs)) in pages.into_iter().rev().enumerate() {
            rank = rank.max(page.columns.len());
            let top = t.max(40) + precision as usize;
            for k in 0..=top {
                let n = page.rows.iter().filter(|&&p| p <= k).count() as i64;
                if n > 0 {
                    cells.entry((s - 1, t, k)).or_default().basis += n;
                }
            }
            for (k, r) in pairs {
                if r == 1 {
                    cells.entry((s - 1, t, k)).or_default().d1 += 1;
                    cells.entry((s, t, k)).or_default().d1 += 1;
                } else {
                    *cells.entry((s - 1, t, k)).or_default().sources.entry(r).or_default() += 1;
                    *cells.entry((s, t, k + r - 1)).or_default().targets.entry(r).or_default() += 1;
                }
            }
            free[t] = page.free;
        }
        if verbose {
            eprintln!(
                "s {s}: {} generators, lift {lifted:.1} s (multiply {:.1}, convert {:.1}, solve {:.1}), pages {:.1} s, largest reduced target {rank}, total {:.1} s, {}",
                modi.generators[s].len(),
                clock.multiply,
                clock.convert,
                clock.solve,
                now.elapsed().as_secs_f64(),
                start.elapsed().as_secs_f64(),
                peak_memory()
            );
        }
        if let Some(path) = state.filter(|_| s <= max_s && saved.elapsed() >= SAVE_AFTER) {
            state::save(path, &run, s, &cells, &free, &d)?;
            saved = Instant::now();
        }
        previous = Some(d);
    }

    Ok(cells
        .into_iter()
        // Beyond k = max(t, 40) the pattern repeats: 0, or the tower of 2-multiples in stem 0.
        .filter(|&((s, t, k), _)| k <= t.max(40) && s <= max_s && 2 * t >= s && 2 * t - s <= stem)
        .map(|((s, weight, k), c)| {
            let e2 = usize::try_from(c.basis - c.d1).expect("a dimension is not negative");
            Row { s, weight, k, e2, sources: c.sources, targets: c.targets }
        })
        .filter(|row| row.e2 > 0)
        .collect())
}

pub fn write(rows: &[Row], out: &mut dyn Write) -> std::io::Result<()> {
    let list =
        |m: &BTreeMap<usize, usize>| m.iter().map(|(r, n)| format!("{r}:{n}")).collect::<Vec<_>>().join(" ");
    writeln!(out, "stem,f,weight,s,k,e2,sources,targets")?;
    for row in rows {
        let (sources, targets) = (list(&row.sources), list(&row.targets));
        writeln!(
            out,
            "{},{},{},{},{},{},{sources},{targets}",
            row.stem(),
            row.filtration(),
            row.weight,
            row.s,
            row.k,
            row.e2
        )?;
    }
    out.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The rows of `data/algnov-120.csv`, which is checked against Ext over C and the published
    /// tables, in a small range.
    #[test]
    fn agrees_with_the_checked_table() {
        let (stem, max_s) = (44, 20);
        let mut out = vec![];
        write(&compute(stem, max_s, 10, false, None).unwrap(), &mut out).unwrap();
        let table = include_str!("../data/algnov-120.csv");
        let mut want: Vec<&str> = table
            .lines()
            .skip(1)
            .filter(|line| {
                let field = |i: usize| line.split(',').nth(i).unwrap().parse::<usize>().unwrap();
                field(0) <= stem && field(3) <= max_s && field(4) <= field(2).max(40)
            })
            .collect();
        let text = String::from_utf8(out).unwrap();
        let mut have: Vec<&str> = text.lines().skip(1).collect();
        want.sort();
        have.sort();
        assert_eq!(have, want);
        assert!(have.len() > 700);
    }

    /// Ext^{1,2t}(BP_*) is cyclic of order 2 for t odd, 4 for t = 2, and 2^{v(t)+2} for t >= 4 even.
    #[test]
    fn one_line() {
        let rows = compute(40, 3, 10, false, None).unwrap();
        for t in 1..=20usize {
            let alive =
                |r: &Row| r.e2 - r.sources.values().sum::<usize>() - r.targets.values().sum::<usize>();
            let length: usize = rows.iter().filter(|r| r.s == 1 && r.weight == t).map(alive).sum();
            let want = match t {
                2 => 2,
                _ if t % 2 == 1 => 1,
                _ => t.trailing_zeros() as usize + 2,
            };
            assert_eq!(length, want, "t = {t}");
        }
    }

    /// A run that is continued from a file gives the same table, and one with other numbers fails.
    #[test]
    fn continues() {
        let path = std::env::temp_dir().join(format!("algnov-test-{}", std::process::id()));
        let first = compute(40, 12, 10, false, Some(&path)).unwrap();
        // The file is from after the step 12 of 13.
        assert_eq!(compute(40, 12, 10, false, Some(&path)).unwrap(), first);
        assert_eq!(compute(40, 12, 10, false, None).unwrap(), first);
        assert!(compute(41, 12, 10, false, Some(&path)).is_err());
        std::fs::remove_file(path).unwrap();
    }
}
