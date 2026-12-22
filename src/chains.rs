//! Bases of the free modules, ordered so that they only grow with the degree.
use crate::{
    modi::Generator,
    mono::{Exp, Monomials, VARS, length, var_degree},
};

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
}

pub fn variables(max: usize) -> usize {
    (0..VARS).filter(|&i| var_degree(i) <= max).count()
}
