//! Generators of E_2 with representatives, and the products with h_0, h_1, h_2, ...
//!
//! Modulo 2 and with v_0 = 1 the E_1-page in degree t is the complex V_s = F_2[q_1, q_2, ...] (x) X_s, filtered
//! by the number of factors phi: E_1 with the power k of I is the subcomplex F_k with phi <= k, and h_0 = v_0
//! is the inclusion of F_k in F_{k+1}. So E_2 is a sum of h_0-towers, one for each pair of the persistence
//! reduction of V_{s-1} -> V_s, and the reduced columns are representatives. See NOTE.md, section 6.
use std::{collections::HashMap, io::Write, path::Path};

use rayon::prelude::*;

use crate::{
    modi::{Generator, ModI, product, xor},
    mono::{Exp, Monomials, VARS},
};

/// The terms (F, x) of the images of the generators of one C_{s+1} under a map to C_s.
pub type Images = Vec<Vec<(Exp, usize)>>;

/// A matrix over F_2 by rows.
#[derive(Clone, Default)]
pub struct Bits {
    pub words: usize,
    pub rows: Vec<u64>,
}

impl Bits {
    pub fn new(height: usize, width: usize) -> Self {
        let words = width.div_ceil(64);
        Self { words, rows: vec![0; height * words] }
    }
    pub fn row(&self, i: usize) -> &[u64] {
        &self.rows[i * self.words..][..self.words]
    }
}

pub fn ones(v: &[u64]) -> impl Iterator<Item = usize> + '_ {
    v.iter().enumerate().flat_map(|(w, &x)| (0..64).filter(move |b| x >> b & 1 == 1).map(move |b| w * 64 + b))
}

pub fn last(v: &[u64]) -> Option<usize> {
    v.iter().rposition(|&x| x != 0).map(|w| w * 64 + 63 - v[w].leading_zeros() as usize)
}

/// One V_s in one degree t. Its basis is numbered by phi first.
#[derive(Default)]
pub struct Level {
    /// The number of factors of each basis element.
    pub phi: Vec<usize>,
    /// The chain at each number, and the number of each chain.
    pub order: Vec<u32>,
    pub rank: Vec<u32>,
    /// For each leading (that is, last) term of a cocycle: the row of the cocycle and the power of I from which
    /// on it is a boundary.
    pub by_last: HashMap<usize, (usize, usize)>,
    pub cocycles: Bits,
}

/// v_0^{a} times the tower with this leading term.
pub type Combination = Vec<(usize, usize)>;

impl Level {
    /// The numbers of the basis elements from the number of factors of each chain.
    pub fn sorted(phi: &[usize]) -> Self {
        let mut order: Vec<u32> = (0..phi.len() as u32).collect();
        order.sort_by_key(|&c| (phi[c as usize], c));
        let mut rank = vec![0; phi.len()];
        for (i, &c) in order.iter().enumerate() {
            rank[c as usize] = i as u32;
        }
        Level { phi: order.iter().map(|&c| phi[c as usize]).collect(), order, rank, ..Default::default() }
    }

    /// The bits of a sum of chains.
    pub fn bits(&self, chains: impl Iterator<Item = usize>) -> Vec<u64> {
        let mut y = vec![0u64; self.phi.len().div_ceil(64)];
        for c in chains {
            let i = self.rank[c] as usize;
            y[i / 64] ^= 1 << (i % 64);
        }
        y
    }

    /// The towers that are not zero in the power k of I, a basis of E_2 there.
    pub fn alive(&self, k: usize) -> Vec<usize> {
        self.towers().into_iter().filter(|f| self.phi[*f] <= k && k < self.by_last[f].1).collect()
    }

    /// The persistence reduction of d, from the level `from` to this one.
    pub fn reduce_boundaries(&mut self, from: &Level, d: Bits) {
        self.cocycles.words = d.words;
        for (e, &death) in from.phi.iter().enumerate() {
            // The leading term of a cocycle gives nothing new.
            if from.by_last.contains_key(&e) {
                continue;
            }
            let mut y = d.row(e).to_vec();
            let f = loop {
                let f = last(&y).expect("all other towers in degrees t > 0 are finite");
                match self.by_last.get(&f) {
                    Some(&(row, _)) => xor(&mut y, self.cocycles.row(row)),
                    None => break f,
                }
            };
            assert!(self.phi[f] <= death);
            self.by_last.insert(f, (self.cocycles.rows.len() / d.words, death));
            self.cocycles.rows.extend(y);
        }
    }

    /// Write a cocycle of F_k as a sum of v_0^a z, without boundaries of F_k.
    pub fn reduce(&self, y: &mut [u64], k: usize) -> Combination {
        let mut out = vec![];
        while let Some(f) = last(y) {
            let &(row, death) = self.by_last.get(&f).expect("a cocycle");
            assert!(self.phi[f] <= k);
            if death > k {
                out.push((k - self.phi[f], f));
            }
            xor(y, self.cocycles.row(row));
        }
        out
    }

    /// The numbers of the leading terms of the towers of positive length.
    pub fn towers(&self) -> Vec<usize> {
        let mut out: Vec<usize> =
            self.by_last.iter().filter(|(f, (_, death))| self.phi[**f] < *death).map(|(&f, _)| f).collect();
        out.sort();
        out
    }
}

pub struct Names<'a> {
    monos: &'a Monomials,
    modi: &'a ModI,
    /// `levels[s][t]`.
    pub levels: Vec<Vec<Level>>,
    /// For h_1, h_2, ...: `products[n - 1][(s, t, f)]`, where missing means zero or out of range.
    products: Vec<HashMap<(usize, usize, usize), Combination>>,
    /// The chain maps over h_1, h_2, ....
    pub maps: Vec<Vec<Images>>,
}

/// The terms t^F (x) q^K of the coaction of q^J, where q_n -> sum q_i (x) t_{n-i}^{2^i}. Equal terms cancel.
pub fn coaction(j: &Exp, out: &mut dyn FnMut(&Exp, &Exp)) {
    fn go(n: usize, bit: u32, j: &Exp, f: &mut Exp, k: &mut Exp, out: &mut dyn FnMut(&Exp, &Exp)) {
        if n == VARS {
            return out(f, k);
        }
        if j[n] >> bit == 0 {
            return go(n + 1, 0, j, f, k, out);
        }
        if j[n] >> bit & 1 == 0 {
            return go(n, bit + 1, j, f, k, out);
        }
        // q_{n+1}^{2^bit} goes to the sum of q_i^{2^bit} t_{n+1-i}^{2^{i + bit}}.
        for i in 0..=n + 1 {
            let (q, t) = (1 << bit, if i > n { 0 } else { 1u8 << (i as u32 + bit) });
            if i > 0 {
                k[i - 1] += q;
            }
            if i <= n {
                f[n - i] += t;
            }
            go(n, bit + 1, j, f, k, out);
            if i > 0 {
                k[i - 1] -= q;
            }
            if i <= n {
                f[n - i] -= t;
            }
        }
    }
    go(0, 0, j, &mut [0; VARS], &mut [0; VARS], out);
}

/// The chain maps C_{s+1} -> C_s over the class h_n, for all s: `maps[s][g]`.
fn chain_map(monos: &Monomials, modi: &ModI, n: usize) -> Vec<Images> {
    let shift = 1usize << (n - 1);
    let first =
        modi.generators[1].iter().map(|g| if g.degree == shift { vec![([0; VARS], 0)] } else { vec![] });
    let mut maps: Vec<Images> = vec![first.collect()];
    for s in 1..modi.generators.len() - 1 {
        let (source, target) = (&modi.chains[s], &modi.chains[s - 1]);
        let image = |g: &Generator| {
            let Some(t) = g.degree.checked_sub(shift) else { return vec![] };
            let mut y = vec![0u64; target.count[t].div_ceil(64)];
            for (f, x) in &g.terms {
                for (e, z) in &maps[s - 1][*x] {
                    product(f, e, &mut |m| {
                        let c = target.position[*z][monos.find(&m)] as usize;
                        y[c / 64] ^= 1 << (c % 64);
                    });
                }
            }
            let x = modi.solvers[s][t].solve(&mut y).expect("the chain map lifts");
            ones(&x)
                .map(|c| (source.exponent(monos, &modi.generators[s], c, t), source.generator[c] as usize))
                .collect()
        };
        let next = modi.generators[s + 1].par_iter().map(image).collect();
        maps.push(next);
    }
    maps
}

impl<'a> Names<'a> {
    /// All s for which the resolution is known up to s + 1, and all h_n in range.
    pub fn new(monos: &'a Monomials, modi: &'a ModI) -> Self {
        let max = monos.max;
        let count = (1..).take_while(|n| 1 << (n - 1) <= max).count();
        let maps: Vec<_> = (1..=count).into_par_iter().map(|n| chain_map(monos, modi, n)).collect();
        let mut names = Self { monos, modi, levels: vec![], products: vec![HashMap::new(); count], maps };
        let mut levels: Vec<Level> = (0..=max).map(|t| names.level(0, t)).collect();
        levels[0].by_last.insert(0, (0, usize::MAX));
        levels[0].cocycles = Bits { words: 1, rows: vec![1] };
        names.levels.push(levels);
        for s in 0..modi.generators.len() - 1 {
            let d: Images = modi.generators[s + 1].iter().map(|g| g.terms.clone()).collect();
            let next: Vec<Level> = (0..max + 1)
                .into_par_iter()
                .rev()
                .with_max_len(1)
                .map(|t| {
                    let mut level = names.level(s + 1, t);
                    let d = names.matrix(s, t, &d, 0, &level);
                    level.reduce_boundaries(&names.levels[s][t], d);
                    level
                })
                .collect();
            names.levels.push(next.into_iter().rev().collect());
            let mut products = vec![];
            for (n, maps) in names.maps.iter().enumerate() {
                let shift = 1 << n;
                let found: Vec<_> = (0..=max.saturating_sub(shift))
                    .into_par_iter()
                    .filter(|t| t + shift <= max)
                    .flat_map_iter(|t| {
                        let (from, to) = (&names.levels[s][t], &names.levels[s + 1][t + shift]);
                        let towers = from.towers();
                        let map = if towers.is_empty() {
                            Bits::default()
                        } else {
                            names.matrix(s, t, &maps[s], shift, to)
                        };
                        let multiply = |f: usize| {
                            let mut y = vec![0; map.words];
                            for i in ones(from.cocycles.row(from.by_last[&f].0)) {
                                xor(&mut y, map.row(i));
                            }
                            ((s, t, f), to.reduce(&mut y, from.phi[f]))
                        };
                        towers.into_iter().map(multiply).collect::<Vec<_>>()
                    })
                    .collect();
                products.push(found);
            }
            for (all, found) in names.products.iter_mut().zip(products) {
                all.extend(found);
            }
        }
        names
    }

    fn level(&self, s: usize, t: usize) -> Level {
        let phi = self.modi.chains[s].lengths(self.monos, &self.modi.generators[s], t);
        Level::sorted(&phi)
    }

    /// The map V_s -> V_{s+1} from degree t to t + shift that is dual to a map C_{s+1} -> C_s.
    pub fn matrix(&self, s: usize, t: usize, images: &Images, shift: usize, to: &Level) -> Bits {
        let (chains, monos) = (&self.modi.chains, self.monos);
        let from = self.level(s, t);
        // For each generator x of C_s and each F: the generators whose image has the term (F, x).
        let mut terms: Vec<HashMap<Exp, Vec<usize>>> = vec![HashMap::new(); self.modi.generators[s].len()];
        for (g, image) in images.iter().enumerate() {
            if self.modi.generators[s + 1][g].degree <= t + shift {
                for (f, x) in image {
                    terms[*x].entry(*f).or_default().push(g);
                }
            }
        }
        let mut out = Bits::new(from.phi.len(), to.phi.len());
        if out.words > 0 {
            out.rows.par_chunks_mut(out.words).enumerate().for_each(|(i, row)| {
                let c = from.order[i] as usize;
                let x = chains[s].generator[c] as usize;
                let e = chains[s].exponent(monos, &self.modi.generators[s], c, t);
                coaction(&e, &mut |f, k| {
                    if let Some(list) = terms[x].get(f) {
                        let k = monos.find(k);
                        for &g in list {
                            let j = to.rank[chains[s + 1].position[g][k] as usize] as usize;
                            row[j / 64] ^= 1 << (j % 64);
                        }
                    }
                });
            });
        }
        out
    }

    /// The class of a cocycle in F_k that is given by its chains.
    pub fn class(&self, s: usize, t: usize, k: usize, chains: impl Iterator<Item = usize>) -> Combination {
        let level = &self.levels[s][t];
        level.reduce(&mut level.bits(chains), k)
    }

    /// The basis of E_2 in one degree: each name, and the chains of its cocycle.
    pub fn classes(&self, s: usize, t: usize, k: usize) -> Vec<(String, Vec<usize>)> {
        let level = &self.levels[s][t];
        let alive = level.alive(k).into_iter();
        alive
            .map(|f| {
                let cocycle = level.cocycles.row(level.by_last[&f].0);
                let chains = ones(cocycle).map(|i| level.order[i] as usize).collect();
                (self.term(s, t, k - level.phi[f], f), chains)
            })
            .collect()
    }

    /// The basis element with number f, times v_0^a.
    pub fn term(&self, s: usize, t: usize, a: usize, f: usize) -> String {
        let c = self.levels[s][t].order[f] as usize;
        let e = self.modi.chains[s].exponent(self.monos, &self.modi.generators[s], c, t);
        let mut out = String::new();
        let powers = std::iter::once((0, a)).chain(e.iter().enumerate().map(|(i, &x)| (i + 1, x as usize)));
        for (i, x) in powers.filter(|&(_, x)| x > 0) {
            out += &if x == 1 { format!("v{i} ") } else { format!("v{i}^{x} ") };
        }
        let (x, start) = (self.modi.chains[s].generator[c] as usize, &self.modi.generators[s]);
        debug_assert!(start[x].degree <= t);
        out + &format!("[{s}-{x}]")
    }

    pub fn sum(&self, s: usize, t: usize, sum: &Combination) -> String {
        if sum.is_empty() {
            return "0".into();
        }
        sum.iter().map(|&(a, f)| self.term(s, t, a, f)).collect::<Vec<_>>().join(" + ")
    }

    /// Write the generators of the resolution, the towers with their cocycles, and the products.
    pub fn write(&self, dir: &Path, stem: usize, max_s: usize) -> std::io::Result<()> {
        let create = |name: &str| std::fs::File::create(dir.join(name)).map(std::io::BufWriter::new);
        let mut out = create("resolution.csv")?;
        writeln!(out, "generator,s,weight,differential")?;
        for (s, generators) in self.modi.generators.iter().enumerate().take(max_s + 1) {
            for (i, g) in generators.iter().enumerate() {
                let term = |(e, x): &(Exp, usize)| {
                    let e: Vec<String> = e.iter().map(u8::to_string).collect();
                    format!("{}[{}-{x}]", e.join("."), s.saturating_sub(1))
                };
                let terms: Vec<String> = g.terms.iter().map(term).collect();
                writeln!(out, "[{s}-{i}],{s},{},{}", g.degree, terms.join(" + "))?;
            }
        }
        out.flush()?;
        let mut out = create("towers.csv")?;
        let count = self.products.len();
        let h: Vec<String> = (1..=count).map(|n| format!("h{n}")).collect();
        writeln!(out, "name,stem,f,weight,s,k,length,{},cocycle", h.join(","))?;
        for (s, levels) in self.levels.iter().enumerate().take(max_s + 1) {
            for (t, level) in levels.iter().enumerate().filter(|(t, _)| 2 * t >= s && 2 * t - s <= stem) {
                for f in level.towers() {
                    let (row, death) = level.by_last[&f];
                    let k = level.phi[f];
                    let length = if death == usize::MAX { String::new() } else { (death - k).to_string() };
                    write!(out, "{},{},{},{t},{s},{k},{length}", self.term(s, t, 0, f), 2 * t - s, s + k)?;
                    for n in 0..count {
                        // Empty where the target is out of range.
                        let known = self.products[n].get(&(s, t, f)).filter(|_| s < max_s);
                        let target = known.map(|x| self.sum(s + 1, t + (1 << n), x));
                        write!(out, ",{}", target.unwrap_or_default())?;
                    }
                    let mut cocycle: Vec<usize> = ones(level.cocycles.row(row)).collect();
                    cocycle.reverse();
                    let cocycle = cocycle.into_iter().map(|g| (k - level.phi[g], g)).collect();
                    writeln!(out, ",{}", self.sum(s, t, &cocycle))?;
                }
            }
        }
        out.flush()
    }
}
