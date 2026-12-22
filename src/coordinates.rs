//! The change between the coordinates t_i and l'_i = eta_R(l_i) of BP_*BP in a matrix of functionals.
//!
//! l'_n = t_n + sum_{0<i<n} l_i t_{n-i}^{2^i} + l_n involves neither the generators of the rows nor
//! those of the columns. So a matrix splits into one block for each generator of the rows and each
//! group of generators of the columns, and most blocks are small enough to be changed in the cache.
//! For one n the summands are added one after the other, each with the binomial formula.
use rayon::prelude::*;

use crate::{
    chains::{Chains, variables},
    lift::Table,
    matrix::{Int, UNROLL, add_all, add_multiple},
    mono::{Monomials, VARS, var_degree},
};

/// About how many columns a block has in the last degree.
const WIDTH: usize = 1024;

/// By v and the position of a monomial e, which does not depend on its power of x_1: the exponent
/// of x_{v+1} in e (not for v = 0) and, if that is positive, the positions of the monomials
/// e / x_{v+1} * x_{v-i}^{2^{i+1}} for i <= v (with x_0 = 1).
pub struct Rows(Vec<Vec<(u8, [u32; VARS])>>);

/// Intervals of positions that are mapped to intervals: from, to, length.
type Runs = Vec<(usize, usize, usize)>;

/// A group of generators of the columns, with all the chains that belong to them.
pub struct Columns {
    /// The positions of these chains among all, and how many there are in each degree.
    positions: Vec<u32>,
    count: Vec<usize>,
    /// By i and j - 1, for i >= 1: multiplication by x_{i+1}^j on the positions in the group.
    times: Vec<Vec<Runs>>,
}

impl Rows {
    pub fn new(monos: &Monomials) -> Self {
        let links = |v: usize| {
            let link = |e: &[u8; VARS]| {
                let mut from = [u32::MAX; VARS];
                if v > 0 && e[v] > 0 {
                    for i in 0..=v {
                        let mut f = *e;
                        f[0] = 0;
                        f[v] -= 1;
                        if i < v {
                            f[v - i - 1] += 1 << (i + 1);
                        }
                        from[i] = monos.find(&f) as u32;
                    }
                }
                (e[v], from)
            };
            monos.list[monos.max].iter().map(link).collect()
        };
        Self((0..VARS).map(links).collect())
    }
}

impl Columns {
    /// All groups, for generators of the given degrees.
    pub fn groups(monos: &Monomials, chains: &Chains, degrees: &[usize]) -> Vec<Self> {
        let mut groups = vec![];
        let mut first = 0;
        while first < degrees.len() {
            let mut width = 0;
            let mut last = first;
            while last < degrees.len() && (last == first || width < WIDTH) {
                width += monos.count(monos.max - degrees[last]);
                last += 1;
            }
            groups.push(Self::new(monos, chains, degrees, first..last));
            first = last;
        }
        groups
    }

    fn new(monos: &Monomials, chains: &Chains, degrees: &[usize], group: std::ops::Range<usize>) -> Self {
        let mut positions: Vec<u32> = (0..chains.start.len() as u32)
            .filter(|&c| group.contains(&(chains.generator[c as usize] as usize)))
            .collect();
        // In the order of the degree, and then of the degree without the power of x_2. So x_2 takes
        // the chains that start in one degree to an interval.
        positions.sort_by_key(|&c| {
            let start = chains.start[c as usize] as usize;
            let g = chains.generator[c as usize] as usize;
            let e = &monos.list[start - degrees[g]][chains.rest[c as usize] as usize];
            (start, start - e[1] as usize * var_degree(1), c)
        });
        let count = (0..=monos.max)
            .map(|t| positions.partition_point(|&c| chains.start[c as usize] as usize <= t))
            .collect();
        let mut place = vec![u32::MAX; chains.start.len()];
        for (new, &c) in positions.iter().enumerate() {
            place[c as usize] = new as u32;
        }
        let times = |i: usize| {
            // Where x_{i+1} takes each position, as long as the degree is not too large.
            let step = |&c: &u32| {
                let g = chains.generator[c as usize] as usize;
                let m = chains.start[c as usize] as usize - degrees[g];
                let e = monos.times[i][m].get(chains.rest[c as usize] as usize)?;
                chains.position[g].get(*e as usize).map(|&c| place[c as usize])
            };
            let step: Vec<Option<u32>> = positions.iter().map(step).collect();
            let mut image: Vec<Option<u32>> = (0..positions.len() as u32).map(Some).collect();
            let mut powers = vec![];
            for _ in 0..monos.max / var_degree(i) {
                for x in &mut image {
                    *x = x.and_then(|x| step[x as usize]);
                }
                powers.push(runs(&image));
            }
            powers
        };
        let times = (0..variables(monos.max)).map(|i| if i == 0 { vec![] } else { times(i) }).collect();
        Self { positions, count, times }
    }
}

fn runs(image: &[Option<u32>]) -> Runs {
    let mut runs: Runs = vec![];
    for (from, to) in image.iter().enumerate() {
        let Some(to) = to.map(|to| to as usize) else { continue };
        match runs.last_mut() {
            Some((a, b, n)) if *a + *n == from && *b + *n == to => *n += 1,
            _ => runs.push((from, to, 1)),
        }
    }
    runs
}

/// Rewrite left-linear functionals on BP_*BP (x) X, given by their values on monomials in the t_i, as
/// values on monomials in the l'_i, or back. The rows of the table are the chains `chains`, for
/// generators of the given degrees.
pub fn change<'a>(
    monos: &'a Monomials,
    rows: &'a Rows,
    (chains, degrees): (&Chains, &[usize]),
    groups: &'a [Columns],
    table: &mut Table,
    back: bool,
) {
    // The rows of each generator: degree, position of the monomial, entries.
    let mut by_generator: Vec<Vec<(usize, usize, &mut [Int])>> = degrees.iter().map(|_| vec![]).collect();
    for (t, table) in table.iter_mut().enumerate() {
        let width: usize = groups.iter().map(|g| g.count[t]).sum();
        if width > 0 {
            for (r, row) in table.chunks_exact_mut(width).enumerate() {
                by_generator[chains.generator[r] as usize].push((t, chains.rest[r] as usize, row));
            }
        }
    }
    by_generator.par_iter_mut().zip(degrees).with_max_len(1).for_each(|(entries, &degree)| {
        let changed = |columns: &'a Columns| {
            let mut parts = vec![vec![]; monos.max + 1];
            let mut any = 0;
            for (t, _, row) in entries.iter() {
                let positions = &columns.positions[..columns.count[*t]];
                parts[*t].extend(positions.iter().map(|&p| {
                    any |= row[p as usize];
                    row[p as usize]
                }));
            }
            if any == 0 {
                return None;
            }
            let mut block = Block { monos, rows, columns, degree, parts };
            block.change(back);
            Some(block)
        };
        let blocks: Vec<Block> = groups.par_iter().with_max_len(1).filter_map(changed).collect();
        entries.par_iter_mut().with_min_len(8).for_each(|(t, a, row)| {
            for block in &blocks {
                let n = block.columns.count[*t];
                for (&p, &v) in block.columns.positions.iter().zip(&block.parts[*t][*a * n..][..n]) {
                    row[p as usize] = v;
                }
            }
        });
    });
}

/// The part of a table for one generator of the rows and one group of columns.
struct Block<'a> {
    monos: &'a Monomials,
    rows: &'a Rows,
    columns: &'a Columns,
    /// The degree of the generator of the rows.
    degree: usize,
    /// By the degree t, row major.
    parts: Vec<Vec<Int>>,
}

impl Block<'_> {
    fn change(&mut self, back: bool) {
        let vars = 0..variables(self.monos.max);
        let order: Vec<usize> = if back { vars.collect() } else { vars.rev().collect() };
        for v in order {
            for i in 0..=v {
                self.add(v, i, back);
            }
        }
    }

    /// Replace x_{v+1} by x_{v+1} + l_{i+1} x_{v-i}^{2^{i+1}} (with x_0 = 1), or by the difference.
    fn add(&mut self, v: usize, i: usize, minus: bool) {
        let (monos, columns, links) = (self.monos, self.columns, &self.rows.0[v]);
        let step = var_degree(i);
        for t in (self.degree + var_degree(v)..=monos.max).rev() {
            let width = columns.count[t];
            if width == 0 {
                break;
            }
            let (low, high) = self.parts.split_at_mut(t);
            for (r, out) in high[0].chunks_exact_mut(width).enumerate() {
                let e = if v == 0 { t - self.degree - monos.rest_degree[r] } else { links[r].0 as usize };
                let mut from = r;
                let mut sources = (1..=e).map_while(|j| {
                    if v > 0 {
                        from = links[from].1[i] as usize;
                    }
                    let n = columns.count[t - j * step];
                    let c = monos.binomial[e][j];
                    let c = if minus && j % 2 == 1 { c.wrapping_neg() } else { c };
                    (n > 0).then(|| (j, c, &low[t - j * step][from * n..][..n]))
                });
                if i > 0 {
                    for (j, c, source) in sources {
                        for &(from, to, n) in
                            columns.times[i][j - 1].iter().take_while(|run| run.0 < source.len())
                        {
                            let n = n.min(source.len() - from);
                            add_multiple(&mut out[to..][..n], c, &source[from..][..n]);
                        }
                    }
                    continue;
                }
                // Multiplication by l_1 does not change the position.
                loop {
                    let mut factors = [0 as Int; UNROLL];
                    let mut parts: [&[Int]; UNROLL] = [&[]; UNROLL];
                    let mut n = 0;
                    for (_, c, part) in sources.by_ref().take(UNROLL) {
                        (factors[n], parts[n]) = (c, part);
                        n += 1;
                    }
                    // The parts get shorter. What is common to all goes together.
                    let common = if n == UNROLL { parts[n - 1].len() } else { 0 };
                    if common > 0 {
                        add_all(&mut out[..common], &factors, &parts);
                    }
                    for (&c, part) in factors[..n].iter().zip(&parts) {
                        add_multiple(&mut out[common..], c, &part[common..]);
                    }
                    if n < UNROLL {
                        break;
                    }
                }
            }
        }
    }
}
