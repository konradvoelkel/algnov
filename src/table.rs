//! The whole computation: from a range of stems to the table of the spectral sequence.
use std::{
    collections::BTreeMap,
    io::Write,
    path::Path,
    time::{Duration, Instant},
};

use rayon::prelude::*;

use crate::{
    cofibre::{Cofibre, KINDS},
    groups::Group,
    lift::{Context, Timings},
    matrix::Int,
    modi::ModI,
    mono::{Monomials, hazewinkel},
    names::Names,
    novikov::Differential,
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
/// saved there now and then. With `folder` the names, the products and the named differentials are
/// written to files there; with `cofibres` also those of the cofibres of 2, eta and nu, one folder for each.
pub fn compute(
    stem: usize,
    max_s: usize,
    precision: u32,
    verbose: bool,
    state: Option<&Path>,
    folder: Option<&Path>,
    cofibres: bool,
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
    let names = folder.map(|_| Names::new(&monos, &modi));
    if verbose && names.is_some() {
        eprintln!("names and products, {:.1} s, {}", start.elapsed().as_secs_f64(), peak_memory());
    }
    let mut named = vec![];
    let mut cofibres: Vec<(&str, Cofibre)> = match &names {
        Some(names) if cofibres => {
            KINDS.par_iter().map(|&(name, kind)| (name, Cofibre::new(names, &modi, max, kind))).collect()
        }
        _ => vec![],
    };
    if verbose && !cofibres.is_empty() {
        eprintln!("cofibres, {:.1} s, {}", start.elapsed().as_secs_f64(), peak_memory());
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
                let page = context.page(s, t, &d, &free[t], names.is_some());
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
            for Differential { k, r, ends } in pairs {
                let wanted = r != 1 && k <= t && (s..=s + stem).contains(&(2 * t + 1));
                if let (Some(names), Some((source, target)), true) = (&names, ends, wanted) {
                    let source = names.class(s - 1, t, k, source.into_iter());
                    let target = names.class(s, t, (k + r).saturating_sub(1), target.into_iter());
                    if r > 0 || !source.is_empty() {
                        assert!(!source.is_empty(), "the source of a differential is not zero");
                        assert!(target.is_empty() == (r == 0), "the target of a differential is not zero");
                        let (source, target) = (names.sum(s - 1, t, &source), names.sum(s, t, &target));
                        named.push((2 * t + 1 - s, s - 1 + k, t, r, source, target));
                    }
                }
                if r == 0 {
                    // Only listed: all d_r vanish.
                } else if r == 1 {
                    cells.entry((s - 1, t, k)).or_default().d1 += 1;
                    cells.entry((s, t, k)).or_default().d1 += 1;
                } else {
                    *cells.entry((s - 1, t, k)).or_default().sources.entry(r).or_default() += 1;
                    *cells.entry((s, t, k + r - 1)).or_default().targets.entry(r).or_default() += 1;
                }
            }
            free[t] = page.free;
        }
        for (_, cofibre) in &mut cofibres {
            cofibre.add(&context, s, &d, stem);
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

    if let Some(folder) = folder {
        cofibres.par_iter().try_for_each(|(name, cofibre)| {
            std::fs::create_dir_all(folder.join(name))?;
            cofibre.write(&folder.join(name), stem, max_s)
        })?;
    }
    if let (Some(names), Some(folder)) = (&names, folder) {
        names.write(folder, stem, max_s)?;
        named.sort();
        let mut out = std::io::BufWriter::new(std::fs::File::create(folder.join("differentials.csv"))?);
        writeln!(out, "stem,f,weight,r,source,target")?;
        for (n, f, w, r, source, target) in named {
            writeln!(out, "{n},{f},{w},{r},{source},{target}")?;
        }
        out.flush()?;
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

/// The groups Ext over BP_*BP in the stems 1 to `stem` and 1 <= s <= `max_s`.
pub fn groups(stem: usize, max_s: usize, precision: u32) -> Vec<Group> {
    let start = Instant::now();
    let max = (stem + max_s) / 2 + 1;
    let monos = Monomials::new(max);
    let (q_in_l, l_in_q) = hazewinkel(&monos);
    let modi = ModI::new(&monos, max_s + 1);
    let names = Names::new(&monos, &modi);
    let context = Context::new(&monos, &modi, &q_in_l, &l_in_q, precision);
    let (mut out, mut last, mut previous) = (vec![], vec![], None);
    // Which basis elements of C_{s-1} are not pivots of cocycles.
    let mut free: Vec<Vec<bool>> = (0..=max).map(|t| vec![true; modi.chains[0].count[t]]).collect();
    for s in 1..=max_s + 1 {
        let d = context.lift(s, previous.as_ref(), &mut Timings::default());
        let lifted = start.elapsed().as_secs_f64();
        let new = context.groups(s, &d, stem, &mut last, &mut free, &names);
        out.extend(std::mem::replace(&mut last, new));
        eprintln!(
            "s {s}: lifted at {lifted:.1} s, groups at {:.1} s, {}",
            start.elapsed().as_secs_f64(),
            peak_memory()
        );
        previous = Some(d);
    }
    out.sort_by_key(|g| (2 * g.t - g.s, g.s));
    out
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
        write(&compute(stem, max_s, 10, false, None, None, false).unwrap(), &mut out).unwrap();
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
        let rows = compute(40, 3, 10, false, None, None, false).unwrap();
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
        let first = compute(40, 12, 10, false, Some(&path), None, false).unwrap();
        // The file is from after the step 12 of 13.
        assert_eq!(compute(40, 12, 10, false, Some(&path), None, false).unwrap(), first);
        assert_eq!(compute(40, 12, 10, false, None, None, false).unwrap(), first);
        assert!(compute(41, 12, 10, false, Some(&path), None, false).is_err());
        std::fs::remove_file(path).unwrap();
    }

    /// The cofibres of 2, eta and nu: the Euler characteristic of the long exact sequence, and some known values.
    #[test]
    fn cofibres() {
        let folder = std::env::temp_dir().join(format!("algnov-cofibres-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        compute(30, 20, 10, false, None, Some(&folder), true).unwrap();
        let read = |name: &str| std::fs::read_to_string(folder.join(name)).unwrap();
        let files: Vec<[String; 3]> = KINDS
            .iter()
            .map(|(name, _)| {
                ["classes", "bottom", "differentials"].map(|file| read(&format!("{name}/{file}.csv")))
            })
            .collect();
        std::fs::remove_dir_all(&folder).unwrap();
        let [two, eta, nu] = &files[..] else { unreachable!() };
        // The bottom cell kills h_0, h_1 and h_2.
        assert!(two[1].contains("\n0,1,0,v0 [0-0],-\n"));
        assert!(eta[1].contains("\n1,1,1,[1-0],-\n"));
        assert!(nu[1].contains("\n3,1,2,[1-1],-\n"));
        // v_1 on the cofibre of 2 lifts h_1; on the others the towers over the top cell start with 2 and 4.
        assert!(two[0].contains("\n2,1,1,0,[1-0],"));
        assert!(eta[0].contains("\n2,1,1,0,v0 [0-0],") && !eta[0].contains("\n2,0,1,"));
        assert!(nu[0].contains("\n4,2,2,0,v0^2 [0-0],") && !nu[0].contains("\n4,1,2,0,v0 "));
        // d_2(h_4) = h_0 h_3^2 is zero on the cofibre of 2, and stays on the others.
        assert!(!two[2].contains("\n15,1,8,2,"));
        assert!(eta[2].contains("\n15,1,8,2,0,0\n") && nu[2].contains("\n15,1,8,2,0,0\n"));
    }

    /// The named classes are as many as the table says, the names do not change the table, and some known
    /// products and differentials are there.
    #[test]
    fn names() {
        let folder = std::env::temp_dir().join(format!("algnov-names-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let (stem, max_s) = (44, 20);
        let rows = compute(stem, max_s, 10, false, None, Some(&folder), false).unwrap();
        assert_eq!(rows, compute(stem, max_s, 10, false, None, None, false).unwrap());
        let read = |name: &str| std::fs::read_to_string(folder.join(name)).unwrap();
        let (towers, differentials) = (read("towers.csv"), read("differentials.csv"));
        std::fs::remove_dir_all(&folder).unwrap();
        let mut count = BTreeMap::new();
        for line in towers.lines().skip(1) {
            let field: Vec<&str> = line.split(',').collect();
            let [t, s, k] = [3, 4, 5].map(|i| field[i].parse::<usize>().unwrap());
            // The tower of 1 does not end.
            let length = field[6].parse().unwrap_or(41);
            for a in 0..length {
                *count.entry((s, t, k + a)).or_insert(0) += 1;
            }
        }
        count.retain(|&(_, t, k), _| k <= t.max(40));
        assert_eq!(count, rows.iter().map(|r| ((r.s, r.weight, r.k), r.e2)).collect());
        // h_1 h_2 = 0, h_2^2 != 0, h_3^2 != 0, and d_2(h_4) = h_0 h_3^2.
        assert!(towers.contains("\n[1-1],3,1,2,1,0,2,0,[2-1],0,"));
        assert!(towers.contains("\n[1-2],7,1,4,1,0,4,[2-2],0,[2-3],"));
        assert!(differentials.contains("\n15,1,8,2,[1-3],v0 [2-3]\n"));
    }

    /// Orders on the 1-line, the group of theta_{4.5}, two products, and that a precision that is too small is refused.
    #[test]
    fn known_groups() {
        if Int::BITS < 64 {
            return;
        }
        let groups = groups(45, 4, 45);
        let find = |stem: usize, s: usize| groups.iter().find(|g| (2 * g.t - g.s, g.s) == (stem, s)).unwrap();
        for t in 1..=23usize {
            let want = match t {
                2 => 2,
                _ if t % 2 == 1 => 1,
                _ => t.trailing_zeros() + 2,
            };
            assert_eq!(find(2 * t - 1, 1).exponents, [want], "t = {t}");
        }
        let mut exponents = find(45, 3).exponents.clone();
        exponents.sort();
        assert_eq!(exponents, [1, 1, 1, 4]);
        // eta nu = 0, and nu^2 is not zero.
        let nu = &find(3, 1).products;
        assert_eq!(nu[0], Some(vec![vec![]]));
        assert_eq!(nu[1], Some(vec![vec![1, 0]]));
        assert!(std::panic::catch_unwind(|| super::groups(45, 4, 8)).is_err());
    }
}
