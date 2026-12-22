//! Bases of the free modules, ordered so that they only grow with the degree.
use crate::{
    modi::Generator,
    mono::{Exp, Monomials, VARS, length, var_degree},
};

const NONE: u32 = u32::MAX;

/// The exponent of a variable in a chain and the chains that [`Chains::links`] describes.
pub type Link = (u8, [u32; VARS]);

/// The basis of Z[x_1, x_2, ...] (x) X in all degrees up to the maximum, for a graded set X.
///
/// A chain is a generator g and a monomial e without x_1. It starts in degree |g| + |e| and has
/// one element x_1^i e g in each degree from there on. The chains are ordered by the degree in
/// which they start, so the basis of degree t is the first `count[t]` chains, and multiplication
/// by x_1 does not change the position.
#[derive(Default)]
pub struct Chains {
    pub generator: Vec<u32>,
    /// The position of e among the monomials of any degree >= |e|.
    pub rest: Vec<u32>,
    pub start: Vec<u32>,
    pub count: Vec<usize>,
    /// The position of the chain (g, e).
    pub position: Vec<Vec<u32>>,
}

impl Chains {
    /// Add the chains that start in the next degree for generators already there.
    pub fn next_degree(&mut self, monos: &Monomials, generators: &[Generator]) {
        let t = self.count.len();
        for (g, x) in generators.iter().enumerate() {
            let m = t - x.degree;
            let known = if m == 0 { 0 } else { monos.count(m - 1) };
            for e in known..monos.count(m) {
                self.push(g, e, t);
            }
        }
        self.count.push(self.start.len());
    }

    /// Add a generator in the last degree.
    pub fn add_generator(&mut self) {
        let t = self.count.len() - 1;
        self.position.push(vec![]);
        self.push(self.position.len() - 1, 0, t);
        self.count[t] += 1;
    }

    fn push(&mut self, g: usize, e: usize, t: usize) {
        assert_eq!(self.position[g].len(), e);
        self.position[g].push(self.start.len() as u32);
        self.generator.push(g as u32);
        self.rest.push(e as u32);
        self.start.push(t as u32);
    }

    /// The monomial of the chain `c` in degree t.
    pub fn exponent(&self, monos: &Monomials, generators: &[Generator], c: usize, t: usize) -> Exp {
        monos.list[t - generators[self.generator[c] as usize].degree][self.rest[c] as usize]
    }

    /// The number of factors of the monomial of each chain, in degree t.
    pub fn lengths(&self, monos: &Monomials, generators: &[Generator], t: usize) -> Vec<usize> {
        (0..self.count[t]).map(|c| length(&self.exponent(monos, generators, c, t))).collect()
    }

    /// For each i, the position of x_{i+1} c for every chain c, or `NONE` beyond the maximum.
    pub fn times(&self, monos: &Monomials, generators: &[Generator]) -> Vec<Vec<u32>> {
        let map = |i: usize| {
            let image = |c: usize| {
                let m = self.start[c] as usize - generators[self.generator[c] as usize].degree;
                match monos.times[i][m].get(self.rest[c] as usize) {
                    Some(&e) => {
                        self.position[self.generator[c] as usize].get(e as usize).copied().unwrap_or(NONE)
                    }
                    None => NONE,
                }
            };
            (0..self.start.len()).map(image).collect()
        };
        (0..VARS).map(map).collect()
    }

    /// For each v >= 1 and chain c: the exponent of x_{v+1} in it, and, if that is positive, the
    /// chains of c / x_{v+1} * x_{v-i}^{2^{i+1}} for i <= v (with x_0 = 1).
    pub fn links(&self, monos: &Monomials, generators: &[Generator]) -> Vec<Vec<Link>> {
        let links = |v: usize| {
            let link = |c: usize| {
                let t = self.start[c] as usize;
                let g = self.generator[c] as usize;
                let e = self.exponent(monos, generators, c, t);
                let mut from = [NONE; VARS];
                if v > 0 && e[v] > 0 {
                    for i in 0..=v {
                        let mut f = e;
                        f[v] -= 1;
                        if i < v {
                            f[v - i - 1] += 1 << (i + 1);
                        }
                        from[i] = self.position[g][monos.find(&f)];
                    }
                }
                (e[v], from)
            };
            (0..self.start.len()).map(link).collect()
        };
        (0..VARS).map(links).collect()
    }
}

pub fn variables(max: usize) -> usize {
    (0..VARS).filter(|&i| var_degree(i) <= max).count()
}
