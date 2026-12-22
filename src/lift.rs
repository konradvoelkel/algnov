//! The lift of the resolution modulo I to one over BP_*BP, modulo I^R.
//!
//! d_s: Z[l] (x) X_{s-1} -> Z[l] (x) X_s is kept as one integer matrix per degree, modulo 2^R.
//! Z[l] contains BP_* with I^k = BP_* n 2^k Z[l] (see NOTE.md), so this is precision I^R.
use rayon::prelude::*;

use crate::{
    modi::{Generator, ModI, Solver, offsets},
    mono::{BaseChange, Monomials, VARS, length, var_degree},
};

/// Matrices with rows (generator x of C_{s-1}, monomial b of degree m) and columns
/// (generator g of C_s, monomial of degree m + |x| - |g|): `[x][m]`, row major.
pub type Table = Vec<Vec<Vec<u16>>>;

pub struct Context<'a> {
    pub monos: &'a Monomials,
    pub modi: &'a ModI,
    pub q_in_l: &'a BaseChange,
    pub l_in_q: &'a BaseChange,
    pub precision: u32,
}

pub struct Timings {
    pub multiply: f64,
    pub convert: f64,
    pub solve: f64,
}

/// c += D b, with D given by the blocks of one row.
fn multiply_row(row: &[u16], b: &[&[u16]], width: usize, out: &mut [u16]) {
    let mut at = 0;
    for block in b {
        let n = if width == 0 { 0 } else { block.len() / width };
        let mut pending: [(u16, &[u16]); 4] = [(0, &[]); 4];
        let mut count = 0;
        for i in 0..n {
            let x = row[at + i];
            if x == 0 {
                continue;
            }
            pending[count] = (x, &block[i * width..][..width]);
            count += 1;
            if count == 4 {
                let [(x0, r0), (x1, r1), (x2, r2), (x3, r3)] = pending;
                for ((((o, a), b), c), d) in out.iter_mut().zip(r0).zip(r1).zip(r2).zip(r3) {
                    *o = o
                        .wrapping_add(x0.wrapping_mul(*a))
                        .wrapping_add(x1.wrapping_mul(*b))
                        .wrapping_add(x2.wrapping_mul(*c))
                        .wrapping_add(x3.wrapping_mul(*d));
                }
                count = 0;
            }
        }
        for (x, r) in &pending[..count] {
            for (o, a) in out.iter_mut().zip(*r) {
                *o = o.wrapping_add(x.wrapping_mul(*a));
            }
        }
        at += n;
    }
}

impl Context<'_> {
    fn zero(&self, source: &[Generator], target: &[Generator]) -> Table {
        let max = self.monos.max;
        source
            .iter()
            .map(|x| {
                (0..=max - x.degree)
                    .map(|m| {
                        let width = *offsets(self.monos, target, m + x.degree).last().unwrap();
                        vec![0; self.monos.count(m) * width]
                    })
                    .collect()
            })
            .collect()
    }

    /// The product of `d` (rows C_{s-2}, columns C_{s-1}) and `y` (rows C_{s-1}, columns C_s).
    pub fn multiply(&self, s: usize, d: &Table, y: &Table) -> Table {
        let (rows, middle, columns) =
            (&self.modi.generators[s - 2], &self.modi.generators[s - 1], &self.modi.generators[s]);
        let mut out = self.zero(rows, columns);
        let mut tasks = vec![];
        for (x, per_x) in out.iter_mut().enumerate() {
            for (m, block) in per_x.iter_mut().enumerate() {
                let n = self.monos.count(m);
                if block.is_empty() {
                    continue;
                }
                let width = block.len() / n;
                for (i, row) in block.chunks_mut(width).enumerate() {
                    tasks.push((x, m, i, row));
                }
            }
        }
        // Largest degree first.
        tasks.sort_by_key(|&(x, m, ..)| std::cmp::Reverse(m + rows[x].degree));
        tasks.into_par_iter().with_max_len(8).for_each(|(x, m, i, row)| {
            let t = m + rows[x].degree;
            let dim = d[x][m].len() / self.monos.count(m);
            let factors: Vec<&[u16]> = (0..middle.len())
                .take_while(|&h| middle[h].degree <= t)
                .map(|h| &y[h][t - middle[h].degree][..])
                .collect();
            multiply_row(&d[x][m][i * dim..][..dim], &factors, row.len(), row);
        });
        out
    }

    /// Rewrite left-linear functionals on BP_*BP, given by their values on monomials in the t_i,
    /// as values on monomials in the l'_i = eta_R(l_i), or back.
    /// l'_n = t_n + sum_{0<i<n} l_i t_{n-i}^{2^i} + l_n.
    fn convert(&self, table: &mut Table, rows: &[Generator], columns: &[Generator], back: bool) {
        let max = self.monos.max;
        // Multiplication of the columns by l_i, from degree t.
        let maps: Vec<Vec<Vec<u32>>> = (0..VARS)
            .map(|i| {
                (0..=max)
                    .map(|t| {
                        let up = t + var_degree(i);
                        if up > max {
                            return vec![];
                        }
                        let at = offsets(self.monos, columns, up);
                        (0..columns.len())
                            .take_while(|&g| columns[g].degree <= t)
                            .flat_map(|g| {
                                let first = at[g] as u32;
                                self.monos.times[i][t - columns[g].degree].iter().map(move |&a| first + a)
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect();
        let vars = 0..(0..VARS).filter(|&i| var_degree(i) <= max).count();
        let order: Vec<usize> = if back { vars.collect() } else { vars.rev().collect() };
        table.par_iter_mut().enumerate().for_each(|(x, blocks)| {
            let degree = rows[x].degree;
            if blocks.iter().all(|b| b.iter().all(|&v| v == 0)) {
                return;
            }
            for &v in &order {
                let mut done = 1;
                while done * var_degree(v) < blocks.len() {
                    for m in (done * var_degree(v)..blocks.len()).rev() {
                        let n = self.monos.count(m);
                        let width = blocks[m].len() / n;
                        if width == 0 {
                            continue;
                        }
                        let (low, high) = blocks.split_at_mut(m);
                        for (r, e) in self.monos.list[m].iter().enumerate() {
                            if (e[v] as usize) < done {
                                continue;
                            }
                            let out = &mut high[0][r * width..][..width];
                            // l_{i+1} t_{v-i}^{2^{i+1}}, with t_0 = 1.
                            for i in 0..=v {
                                let mut f = *e;
                                f[v] -= 1;
                                if i < v {
                                    f[v - i - 1] += 1 << (i + 1);
                                }
                                let from = m - var_degree(i);
                                let w = low[from].len() / self.monos.count(from);
                                let source = &low[from][self.monos.find(&f) * w..][..w];
                                for (&c, &a) in maps[i][from + degree].iter().zip(source) {
                                    let o = &mut out[c as usize];
                                    *o = if back { o.wrapping_sub(a) } else { o.wrapping_add(a) };
                                }
                            }
                        }
                    }
                    done += 1;
                }
            }
        });
    }

    /// Lift d_s, given d_{s-1} (which is not used for s = 1).
    pub fn lift(&self, s: usize, previous: Option<&Table>, clock: &mut Timings) -> Table {
        let g = &self.modi.generators;
        let (monos, max) = (self.monos, self.monos.max);
        let mut correction = self.zero(&g[s - 1], &g[s]);
        for t in 0..=max {
            let at = offsets(monos, &g[s], t);
            for (i, new) in g[s].iter().enumerate().filter(|(_, new)| new.degree == t) {
                for (f, h) in &new.terms {
                    correction[*h][t - g[s - 1][*h].degree][monos.find(f) * at.last().unwrap() + at[i]] = 1;
                }
            }
        }
        let now = std::time::Instant::now();
        self.convert(&mut correction, &g[s - 1], &g[s], false);
        clock.convert += now.elapsed().as_secs_f64();
        let mut total = correction;
        if s == 1 {
            return total;
        }
        let previous = previous.unwrap();
        let now = std::time::Instant::now();
        let mut error = self.multiply(s, previous, &total);
        clock.multiply += now.elapsed().as_secs_f64();
        let now = std::time::Instant::now();
        self.convert(&mut error, &g[s - 2], &g[s], true);
        clock.convert += now.elapsed().as_secs_f64();
        for k in 0..self.precision {
            let now = std::time::Instant::now();
            let correction = self.corrections(s, k, &error);
            clock.solve += now.elapsed().as_secs_f64();
            let Some(mut correction) = correction else { continue };
            assert!(k > 0, "the resolution modulo I is not a complex");
            let now = std::time::Instant::now();
            self.convert(&mut correction, &g[s - 1], &g[s], false);
            clock.convert += now.elapsed().as_secs_f64();
            let now = std::time::Instant::now();
            let mut change = self.multiply(s, previous, &correction);
            clock.multiply += now.elapsed().as_secs_f64();
            let now = std::time::Instant::now();
            self.convert(&mut change, &g[s - 2], &g[s], true);
            clock.convert += now.elapsed().as_secs_f64();
            add(&mut total, &correction);
            add(&mut error, &change);
        }
        let mask = ((1u32 << self.precision) - 1) as u16;
        assert!(error.iter().flatten().flatten().all(|&v| v & mask == 0), "d^2 != 0");
        total
    }

    /// The error is 0 modulo I^k. Its class in I^k/I^{k+1} (x) P splits into one cycle modulo I for
    /// each monomial of degree k in 2, v_1, v_2, ...; return minus a preimage, or `None` if the
    /// class is zero.
    fn corrections(&self, s: usize, k: u32, error: &Table) -> Option<Table> {
        let g = &self.modi.generators;
        let (monos, max) = (self.monos, self.monos.max);
        let (low, high) = (((1u32 << k) - 1) as u16, 1u16 << k);
        // (t, column, solution)
        let solutions: Vec<(usize, usize, usize, usize, Vec<u64>)> = (0..=max)
            .into_par_iter()
            .flat_map_iter(|t| {
                let rows = offsets(monos, &g[s - 2], t);
                let height = *rows.last().unwrap();
                let at = offsets(monos, &g[s], t);
                let width = *at.last().unwrap();
                let words = height.div_ceil(64);
                let mut columns = vec![0u64; width * words];
                let mut hit = vec![false; width];
                for x in 0..rows.len() - 1 {
                    let block = &error[x][t - g[s - 2][x].degree];
                    for (r, row) in block.chunks(width.max(1)).enumerate() {
                        let r = rows[x] + r;
                        for (c, &v) in row.iter().enumerate() {
                            assert!(v & low == 0, "the error is not in I^{k}");
                            if v & high != 0 {
                                columns[c * words + r / 64] |= 1 << (r % 64);
                                hit[c] = true;
                            }
                        }
                    }
                }
                let solver: &Solver = &self.modi.solvers[s - 1][t];
                let mut out = vec![];
                for i in 0..at.len() - 1 {
                    let list = &monos.list[t - g[s][i].degree];
                    for (j, e) in list.iter().enumerate() {
                        let c = at[i] + j;
                        if hit[c] {
                            assert!(length(e) <= k as usize, "a coefficient is not in BP_*");
                            let x = solver
                                .solve(&mut columns[c * words..][..words])
                                .expect("the error is a cycle modulo I, and the resolution is exact");
                            out.push((t, i, j, at[i], x));
                        }
                    }
                }
                out
            })
            .collect();
        if solutions.is_empty() {
            return None;
        }
        let mut correction = self.zero(&g[s - 1], &g[s]);
        for t in 0..=max {
            let at = offsets(monos, &g[s - 1], t);
            let width = *offsets(monos, &g[s], t).last().unwrap();
            for (_, i, j, first, x) in solutions.iter().filter(|y| y.0 == t) {
                let m = t - g[s][*i].degree;
                let n = monos.count(m);
                let expansion = &self.q_in_l.0[m][j * n..][..n];
                for h in 0..at.len() - 1 {
                    let block = &mut correction[h][t - g[s - 1][h].degree];
                    for r in at[h]..at[h + 1] {
                        if x[r / 64] >> (r % 64) & 1 == 1 {
                            let row = &mut block[(r - at[h]) * width + first..][..n];
                            for (o, &c) in row.iter_mut().zip(expansion) {
                                *o = o.wrapping_sub(c << k);
                            }
                        }
                    }
                }
            }
        }
        Some(correction)
    }
}

fn add(a: &mut Table, b: &Table) {
    a.par_iter_mut().zip(b).for_each(|(a, b)| {
        for (x, y) in a.iter_mut().flatten().zip(b.iter().flatten()) {
            *x = x.wrapping_add(*y);
        }
    });
}
