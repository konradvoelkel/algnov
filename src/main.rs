//! The algebraic Novikov spectral sequence at 2: `algnov STEM MAX_S PRECISION [OUT.csv]`.
//!
//! Output lines `stem,f,weight,s,k,e2,sources,targets`: the dimension of E_2 and, for r >= 2, how
//! many d_r leave and arrive (as `r:count` lists).
mod chains;
mod lift;
mod matrix;
mod modi;
mod mono;
mod novikov;

use std::{collections::BTreeMap, io::Write, time::Instant};

use lift::{Context, Timings};
use rayon::prelude::*;

#[derive(Default)]
struct Cell {
    basis: i64,
    d1: i64,
    sources: BTreeMap<usize, usize>,
    targets: BTreeMap<usize, usize>,
}

fn peak_memory() -> String {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    status.lines().find(|l| l.starts_with("VmHWM")).unwrap_or("").split_whitespace().skip(1).collect()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let number = |i: usize| args[i].parse::<usize>().expect("a number");
    let (stem, max_s, precision) = (number(1), number(2), number(3) as u32);
    assert!((1..matrix::Int::BITS).contains(&precision));
    let start = Instant::now();
    let max = (stem + max_s) / 2;
    let monos = mono::Monomials::new(max);
    let (q_in_l, l_in_q) = mono::hazewinkel(&monos);
    let modi = modi::ModI::new(&monos, max_s + 1);
    let total: usize = modi.generators.iter().map(Vec::len).sum();
    eprintln!("t <= {max}: {total} generators modulo I, {:.1} s, {}", start.elapsed().as_secs_f64(), peak_memory());
    let context = Context::new(&monos, &modi, &q_in_l, &l_in_q, precision);

    let mut cells: BTreeMap<(usize, usize, usize), Cell> = BTreeMap::new();
    let mut previous = None;
    // Which basis elements of C_{s-1} are not targets of cancelled pairs.
    let mut free: Vec<Vec<bool>> = (0..=max).map(|t| vec![true; modi.chains[0].count[t]]).collect();
    for s in 1..=max_s + 1 {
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
        eprintln!(
            "s {s}: {} generators, lift {lifted:.1} s (multiply {:.1}, convert {:.1}, solve {:.1}), pages {:.1} s, largest reduced target {rank}, total {:.1} s, {}",
            modi.generators[s].len(), clock.multiply, clock.convert, clock.solve,
            now.elapsed().as_secs_f64(), start.elapsed().as_secs_f64(), peak_memory()
        );
        previous = Some(d);
    }

    let mut out: Box<dyn Write> = match args.get(4) {
        Some(path) => Box::new(std::io::BufWriter::new(std::fs::File::create(path).unwrap())),
        None => Box::new(std::io::stdout().lock()),
    };
    writeln!(out, "stem,f,weight,s,k,e2,sources,targets").unwrap();
    let list = |m: &BTreeMap<usize, usize>| m.iter().map(|(r, n)| format!("{r}:{n}")).collect::<Vec<_>>().join(" ");
    for ((s, t, k), c) in &cells {
        let e2 = c.basis - c.d1;
        if *k > (*t).max(40) || *s > max_s || 2 * t < *s || 2 * t - s > stem || (e2 == 0 && c.sources.is_empty() && c.targets.is_empty()) {
            continue;
        }
        writeln!(out, "{},{},{t},{s},{k},{e2},{},{}", 2 * t - s, s + k, list(&c.sources), list(&c.targets)).unwrap();
    }
}
