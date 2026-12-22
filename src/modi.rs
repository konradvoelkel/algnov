//! The minimal resolution modulo I, over the algebra P* dual to P = F_2[t_1, t_2, ...] with
//! coproduct t_n -> sum t_i (x) t_{n-i}^{2^i}; degrees are halved.
use rayon::prelude::*;

use crate::{
    chains::Chains,
    mono::{Exp, Monomials, VARS},
};

/// All G with r_E r_F = sum r_G, over F_2.
pub fn product(e: &Exp, f: &Exp, out: &mut dyn FnMut(Exp)) {
    // x[i][j] is the exponent of t_i (x) t_j^{2^i}; row 0 and column 0 take what is left.
    fn go(i: usize, j: usize, e: &mut Exp, f: &mut Exp, g: &mut Exp, out: &mut dyn FnMut(Exp)) {
        // g collects the exponents of t_n with i, j >= 1; bits must stay disjoint.
        if i == 0 {
            let mut h = *g;
            for n in 0..VARS {
                if h[n] & e[n] != 0 {
                    return;
                }
                h[n] |= e[n];
                if h[n] & f[n] != 0 {
                    return;
                }
                h[n] |= f[n];
            }
            out(h);
            return;
        }
        let (ni, nj) = if j == 1 { (i - 1, VARS) } else { (i, j - 1) };
        go(ni, nj, e, f, g, out);
        if i + j > VARS {
            return;
        }
        let n = i + j - 1;
        let (e0, f0, g0) = (e[i - 1], f[j - 1], g[n]);
        let mut x = 1u8;
        while x <= e0 && (x as usize) << i <= f0 as usize {
            if g0 & x == 0 {
                e[i - 1] = e0 - x;
                f[j - 1] = f0 - (x << i);
                g[n] = g0 | x;
                go(ni, nj, e, f, g, out);
            }
            x += 1;
        }
        (e[i - 1], f[j - 1], g[n]) = (e0, f0, g0);
    }
    let top = (0..VARS).rev().find(|&i| e[i] > 0).map_or(0, |i| i + 1);
    go(top, VARS, &mut e.clone(), &mut f.clone(), &mut [0; VARS], out);
}

pub struct Generator {
    pub degree: usize,
    /// Terms (F, position of the target generator) of the differential modulo I.
    pub terms: Vec<(Exp, usize)>,
}

/// A solver for x -> x d in one bidegree: rows in echelon form with preimages.
#[derive(Default)]
pub struct Solver {
    words: usize,
    pre_words: usize,
    pivots: Vec<usize>,
    /// Image, then preimage, for each pivot.
    rows: Vec<u64>,
}

impl Solver {
    /// Reduce `e` to zero and return x with x d = e, or `None` if e is not in the image.
    pub fn solve(&self, e: &mut [u64]) -> Option<Vec<u64>> {
        let mut x = vec![0; self.pre_words];
        let stride = self.words + self.pre_words;
        for (i, &p) in self.pivots.iter().enumerate() {
            if e[p / 64] >> (p % 64) & 1 == 1 {
                let row = &self.rows[i * stride..][..stride];
                xor(&mut e[p / 64..], &row[p / 64..self.words]);
                xor(&mut x, &row[self.words..]);
            }
        }
        e.iter().all(|&w| w == 0).then_some(x)
    }
}

fn xor(a: &mut [u64], b: &[u64]) {
    for (x, y) in a.iter_mut().zip(b) {
        *x ^= y;
    }
}

pub struct ModI {
    /// The generators of each C_s, by degree.
    pub generators: Vec<Vec<Generator>>,
    /// The basis of P* (x) X_s, which also indexes Z[l] (x) X_s.
    pub chains: Vec<Chains>,
    /// `solvers[s][t]` for d: C_s -> C_{s-1}.
    pub solvers: Vec<Vec<Solver>>,
}

impl ModI {
    pub fn new(monos: &Monomials, max_s: usize) -> Self {
        let max = monos.max;
        let mut generators = vec![vec![Generator { degree: 0, terms: vec![] }]];
        let mut solvers: Vec<Vec<Solver>> = vec![vec![]];
        let mut first = Chains::default();
        for t in 0..=max {
            first.next_degree(monos, if t == 0 { &[] } else { &generators[0] });
            if t == 0 {
                first.add_generator();
            }
        }
        let mut chains = vec![first];
        // Kernel of C_{s-1} -> C_{s-2} by degree, packed; for s = 1 the positive degrees of C_0.
        let mut kernel: Vec<Vec<Vec<u64>>> = (0..=max)
            .map(|t| {
                let n = monos.count(t);
                let unit = |i: usize| {
                    let mut v = vec![0u64; n.div_ceil(64)];
                    v[i / 64] |= 1 << (i % 64);
                    v
                };
                if t == 0 { vec![] } else { (0..n).map(unit).collect() }
            })
            .collect();
        for s in 1..=max_s {
            let mut new: Vec<Generator> = vec![];
            let mut basis = Chains::default();
            let mut level = vec![];
            let mut next_kernel = vec![];
            #[expect(clippy::needless_range_loop)]
            for t in 0..=max {
                basis.next_degree(monos, &new);
                let target = &chains[s - 1];
                let words = target.count[t].div_ceil(64);
                let old = basis.count[t];
                // At most kernel.len() new generators.
                let pre_words = (old + kernel[t].len()).div_ceil(64);
                let stride = words + pre_words;
                let mut rows = vec![0u64; old * stride];
                if stride > 0 {
                    rows.par_chunks_mut(stride).enumerate().for_each(|(i, row)| {
                        let e = basis.exponent(monos, &new, i, t);
                        for (f, h) in &new[basis.generator[i] as usize].terms {
                            product(&e, f, &mut |k| {
                                let c = target.position[*h][monos.find(&k)] as usize;
                                row[c / 64] ^= 1 << (c % 64);
                            });
                        }
                        row[words + i / 64] |= 1 << (i % 64);
                    });
                }
                let mut solver = Solver { words, pre_words, ..Default::default() };
                let mut ker = vec![];
                let mut add = |mut row: Vec<u64>, solver: &mut Solver| -> bool {
                    for (i, &p) in solver.pivots.iter().enumerate() {
                        if row[p / 64] >> (p % 64) & 1 == 1 {
                            xor(&mut row, &solver.rows[i * stride..][..stride]);
                        }
                    }
                    let first = row[..words].iter().position(|&w| w != 0);
                    if let Some(w) = first {
                        solver.pivots.push(w * 64 + row[w].trailing_zeros() as usize);
                        solver.rows.extend(row);
                        return true;
                    }
                    ker.push(row[words..].to_vec());
                    false
                };
                for i in 0..old {
                    add(rows[i * stride..][..stride].to_vec(), &mut solver);
                }
                let mut fresh = vec![];
                // The image lies in the kernel, so equal ranks mean there is nothing new.
                for z in &kernel[t] {
                    if solver.pivots.len() == kernel[t].len() {
                        break;
                    }
                    let mut e = z.clone();
                    e.resize(words, 0);
                    if solver.solve(&mut e).is_some() {
                        continue;
                    }
                    // The differential of a new generator is the reduced vector.
                    let i = old + fresh.len();
                    let mut row = vec![0; stride];
                    row[..words].copy_from_slice(&e);
                    row[words + i / 64] |= 1 << (i % 64);
                    let mut terms = vec![];
                    for c in (0..target.count[t]).filter(|c| e[c / 64] >> (c % 64) & 1 == 1) {
                        let f = target.exponent(monos, &generators[s - 1], c, t);
                        terms.push((f, target.generator[c] as usize));
                    }
                    fresh.push(Generator { degree: t, terms });
                    assert!(add(row, &mut solver));
                }
                assert_eq!(solver.pivots.len(), kernel[t].len());
                for generator in fresh {
                    new.push(generator);
                    basis.add_generator();
                }
                let used = basis.count[t].div_ceil(64);
                for k in &mut ker {
                    k.truncate(used);
                }
                level.push(solver);
                next_kernel.push(ker);
            }
            kernel = next_kernel;
            generators.push(new);
            solvers.push(level);
            chains.push(basis);
        }
        Self { generators, chains, solvers }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mono::var_degree;

    #[test]

    fn product_is_associative() {
        let monos = Monomials::new(12);
        let mul = |x: &[Exp], y: &[Exp]| {
            let mut out: Vec<Exp> = vec![];
            for e in x {
                for f in y {
                    product(e, f, &mut |g| out.push(g));
                }
            }
            out.sort();
            let mut r: Vec<Exp> = vec![];
            for g in out {
                if r.last() == Some(&g) {
                    r.pop();
                } else {
                    r.push(g);
                }
            }
            r
        };
        let all: Vec<Exp> = monos.list.iter().flatten().copied().collect();
        let deg = |e: &Exp| (0..VARS).map(|i| e[i] as usize * var_degree(i)).sum::<usize>();
        for e in &all {
            for f in all.iter().filter(|f| deg(f) + deg(e) <= 12) {
                for g in all.iter().filter(|g| deg(g) + deg(f) + deg(e) <= 12) {
                    assert_eq!(mul(&mul(&[*e], &[*f]), &[*g]), mul(&[*e], &mul(&[*f], &[*g])));
                }
            }
        }
    }
}
