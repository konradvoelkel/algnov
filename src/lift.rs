//! The lift of the resolution modulo I to one over BP_*BP, modulo I^R.
//!
//! d_s: Z[l] (x) X_{s-1} -> Z[l] (x) X_s is kept as one integer matrix per degree, modulo 2^R.
//! Z[l] contains BP_* with I^k = BP_* n 2^k Z[l] (see NOTE.md), so this is precision I^R.
use std::time::Instant;

use rayon::prelude::*;

use crate::{
    chains::{Link, variables},
    matrix::{Int, add_multiple, mask, multiply},
    modi::ModI,
    mono::{BaseChange, Monomials, length, var_degree},
};

/// The matrix of each degree t, row major, on the chains of C_{s-1} and C_s.
pub type Table = Vec<Vec<Int>>;

pub struct Context<'a> {
    pub monos: &'a Monomials,
    pub modi: &'a ModI,
    pub q_in_l: &'a BaseChange,
    pub l_in_q: &'a BaseChange,
    pub precision: u32,
    /// By s: `Chains::times` and `Chains::links`.
    pub times: Vec<Vec<Vec<u32>>>,
    pub links: Vec<Vec<Vec<Link>>>,
}

#[derive(Default)]
pub struct Timings {
    pub multiply: f64,
    pub convert: f64,
    pub solve: f64,
}

impl<'a> Context<'a> {
    pub fn new(
        monos: &'a Monomials,
        modi: &'a ModI,
        q_in_l: &'a BaseChange,
        l_in_q: &'a BaseChange,
        precision: u32,
    ) -> Self {
        let all = || modi.chains.iter().zip(&modi.generators);
        let times = all().map(|(c, g)| c.times(monos, g)).collect();
        let links = all().map(|(c, g)| c.links(monos, g)).collect();
        Self { monos, modi, q_in_l, l_in_q, precision, times, links }
    }

    fn zero(&self, rows: usize, columns: usize) -> Table {
        let c = &self.modi.chains;
        (0..=self.monos.max).map(|t| vec![0; c[rows].count[t] * c[columns].count[t]]).collect()
    }

    /// Rewrite left-linear functionals on BP_*BP (x) X_{rows}, given by their values on monomials
    /// in the t_i, as values on monomials in the l'_i = eta_R(l_i), or back.
    /// l'_n = t_n + sum_{0<i<n} l_i t_{n-i}^{2^i} + l_n.
    fn convert(&self, table: &mut Table, rows: usize, columns: usize, back: bool) {
        let vars = 0..variables(self.monos.max);
        let order: Vec<usize> = if back { vars.collect() } else { vars.rev().collect() };
        let count = &self.modi.chains[columns].count;
        for &v in &order {
            if v == 0 {
                self.convert_first(table, rows, columns, back);
                continue;
            }
            let links = &self.links[rows][v];
            for done in 1..=self.monos.max / var_degree(v) {
                for t in (done * var_degree(v)..table.len()).rev() {
                    if count[t - 1] == 0 {
                        break;
                    }
                    let (low, high) = table.split_at_mut(t);
                    high[0].par_chunks_mut(count[t]).with_min_len(8).zip(links).for_each(
                        |(out, (e, from))| {
                            if (*e as usize) < done {
                                return;
                            }
                            // l_{i+1} t_{v-i}^{2^{i+1}}, with t_0 = 1.
                            for i in 0..=v {
                                let t = t - var_degree(i);
                                let source = &low[t][from[i] as usize * count[t]..][..count[t]];
                                if i == 0 {
                                    add_multiple(out, if back { Int::MAX } else { 1 }, source);
                                    continue;
                                }
                                for (&c, &a) in self.times[columns][i].iter().zip(source) {
                                    let o = &mut out[c as usize];
                                    *o = if back { o.wrapping_sub(a) } else { o.wrapping_add(a) };
                                }
                            }
                        },
                    );
                }
            }
        }
    }

    /// The step of [`Self::convert`] for l'_1 = t_1 + l_1: the binomial formula along each chain.
    fn convert_first(&self, table: &mut Table, rows: usize, columns: usize, back: bool) {
        /// Columns that are treated together, so that all degrees of them fit into the cache.
        const WIDTH: usize = 2048;
        let count = &self.modi.chains[columns].count;
        let start = &self.modi.chains[rows].start;
        // The rows of one chain in all its degrees, from the first one on.
        let mut by_row: Vec<Vec<&mut [Int]>> = start.iter().map(|_| vec![]).collect();
        for (table, &width) in table.iter_mut().zip(count) {
            if width > 0 {
                for (row, slices) in table.chunks_exact_mut(width).zip(&mut by_row) {
                    slices.push(row);
                }
            }
        }
        let last = self.monos.max;
        by_row.par_iter_mut().zip(start).with_min_len(4).for_each(|(slices, &start)| {
            let Some(widest) = slices.last().map(|s| s.len()) else { return };
            let least = last + 1 - slices.len();
            for c0 in (0..widest).step_by(WIDTH) {
                for i in (1..slices.len()).rev() {
                    let (low, high) = slices.split_at_mut(i);
                    if high[0].len() <= c0 {
                        break;
                    }
                    let e = least + i - start as usize;
                    for j in 1..=i.min(e) {
                        let source = &low[i - j];
                        if source.len() <= c0 {
                            break;
                        }
                        let c = self.monos.binomial[e][j];
                        let c = if back && j % 2 == 1 { c.wrapping_neg() } else { c };
                        if c != 0 {
                            add_multiple(&mut high[0][c0..], c, &source[c0..source.len().min(c0 + WIDTH)]);
                        }
                    }
                }
            }
        });
    }

    /// Lift d_s, given d_{s-1} (which is not used for s = 1).
    pub fn lift(&self, s: usize, previous: Option<&Table>, clock: &mut Timings) -> Table {
        let chains = &self.modi.chains;
        let mut correction = self.zero(s - 1, s);
        for (i, new) in self.modi.generators[s].iter().enumerate() {
            let t = new.degree;
            for (f, h) in &new.terms {
                let row = chains[s - 1].position[*h][self.monos.find(f)] as usize;
                correction[t][row * chains[s].count[t] + chains[s].position[i][0] as usize] = 1;
            }
        }
        let mut total = self.zero(s - 1, s);
        let mut error = if s > 1 { self.zero(s - 2, s) } else { vec![] };
        let mut k = 0;
        loop {
            let now = Instant::now();
            self.convert(&mut correction, s - 1, s, false);
            clock.convert += now.elapsed().as_secs_f64();
            add(&mut total, &correction);
            if s == 1 {
                return total;
            }
            let now = Instant::now();
            let mut change: Table = previous
                .unwrap()
                .iter()
                .zip(&correction)
                .enumerate()
                .map(|(t, (d, y))| multiply(d, y, chains[s - 1].count[t], chains[s].count[t]))
                .collect();
            for (t, change) in change.iter_mut().enumerate() {
                change.resize(chains[s - 2].count[t] * chains[s].count[t], 0);
            }
            clock.multiply += now.elapsed().as_secs_f64();
            let now = Instant::now();
            self.convert(&mut change, s - 2, s, true);
            clock.convert += now.elapsed().as_secs_f64();
            add(&mut error, &change);
            drop(change);
            let now = Instant::now();
            let next = (k..self.precision).find_map(|j| Some((j + 1, self.corrections(s, j, &error)?)));
            clock.solve += now.elapsed().as_secs_f64();
            let Some((after, found)) = next else { break };
            assert!(after > 1, "the resolution modulo I is not a complex");
            (k, correction) = (after, found);
        }
        let bits = mask(self.precision);
        assert!(error.par_iter().flatten().all(|&v| v & bits == 0), "d^2 != 0");
        total
    }

    /// The error is 0 modulo I^k. Its class in I^k/I^{k+1} (x) P splits into one cycle modulo I for
    /// each generator of C_s and each monomial of degree k in 2, v_1, v_2, ...; return minus a
    /// preimage, or `None` if the class is zero.
    fn corrections(&self, s: usize, k: u32, error: &Table) -> Option<Table> {
        let (monos, chains) = (self.monos, &self.modi.chains);
        let generators = &self.modi.generators[s];
        let (low, high) = (mask(k), (1 as Int) << k);
        let solutions: Vec<Vec<(usize, Vec<u64>)>> = (0..monos.max + 1)
            .into_par_iter()
            .with_max_len(1)
            .map(|t| {
                let width = chains[s].count[t];
                if width == 0 {
                    return vec![];
                }
                let words = chains[s - 2].count[t].div_ceil(64);
                let mut columns = vec![0u64; width * words];
                let mut hit = vec![false; width];
                for (r, row) in error[t].chunks_exact(width).enumerate() {
                    for (c, &v) in row.iter().enumerate() {
                        assert!(v & low == 0, "the error is not in I^{k}");
                        if v & high != 0 {
                            columns[c * words + r / 64] |= 1 << (r % 64);
                            hit[c] = true;
                        }
                    }
                }
                let mut rest: Vec<(usize, &mut [u64])> =
                    columns.chunks_exact_mut(words).enumerate().filter(|(c, _)| hit[*c]).collect();
                let solve = |(c, e): &mut (usize, &mut [u64])| {
                    let monomial = chains[s].exponent(monos, generators, *c, t);
                    assert!(length(&monomial) <= k as usize, "a coefficient is not in BP_*");
                    let x = self.modi.solvers[s - 1][t].solve(e);
                    (*c, x.expect("the error is a cycle modulo I, and the resolution is exact"))
                };
                rest.par_iter_mut().map(solve).collect()
            })
            .collect();
        if solutions.iter().all(Vec::is_empty) {
            return None;
        }
        let mut correction = self.zero(s - 1, s);
        for (t, (table, solutions)) in correction.iter_mut().zip(&solutions).enumerate() {
            if solutions.is_empty() {
                continue;
            }
            // The preimages are sums of monomials q^J; write them in the l_i.
            table.par_chunks_mut(chains[s].count[t]).enumerate().for_each(|(r, row)| {
                for (c, _) in solutions.iter().filter(|(_, x)| x[r / 64] >> (r % 64) & 1 == 1) {
                    let g = chains[s].generator[*c] as usize;
                    let m = t - generators[g].degree;
                    let n = monos.count(m);
                    let expansion = &self.q_in_l.0[m][chains[s].rest[*c] as usize * n..][..n];
                    for (&p, &x) in chains[s].position[g].iter().zip(expansion) {
                        let o = &mut row[p as usize];
                        *o = o.wrapping_sub(x << k);
                    }
                }
            });
        }
        Some(correction)
    }
}

fn add(a: &mut Table, b: &Table) {
    a.par_iter_mut().zip(b).for_each(|(a, b)| add_multiple(a, 1, b));
}
