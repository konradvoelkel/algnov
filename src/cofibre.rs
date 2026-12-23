//! The cofibres of 2, eta and nu modulo tau: names, the two cell maps, products and differentials.
//!
//! The complex W of the cofibre of eta or nu is V + q_1^a V inside L (x) X with a = 1 or 2, that of the cofibre of 2 is
//! V/2. Everything else is as for V. See NOTE.md, section 9.
use std::{collections::BTreeMap, io::Write, path::Path};

use rayon::prelude::*;

use crate::{
    lift::{Context, Table},
    modi::{ModI, xor},
    names::{Bits, Combination, Images, Level, Names, ones},
    novikov::Differential,
};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Two,
    /// The cofibre of eta for 1, of nu for 2.
    Cone(usize),
}

pub const KINDS: [(&str, Kind); 3] = [("C2", Kind::Two), ("Ceta", Kind::Cone(1)), ("Cnu", Kind::Cone(2))];

/// The products with h_n for n up to this.
const PRODUCTS: usize = 3;

/// r, and the source and the target as numbers of basis elements. No target if it is not known.
type Row = (usize, Vec<usize>, Option<Vec<usize>>);

/// A basis of a kernel, each element with its leading term.
type Kernel = Vec<(usize, Vec<u64>)>;

pub struct Cofibre<'a> {
    names: &'a Names<'a>,
    modi: &'a ModI,
    max: usize,
    kind: Kind,
    pub levels: Vec<Vec<Level>>,
    /// By (s, t, k).
    differentials: BTreeMap<(usize, usize, usize), Vec<Row>>,
    /// Which basis elements are not targets of cancelled pairs, by t; not for the cofibre of 2.
    free: Vec<Vec<bool>>,
}

impl<'a> Cofibre<'a> {
    pub fn new(names: &'a Names<'a>, modi: &'a ModI, max: usize, kind: Kind) -> Self {
        let mut out =
            Self { names, modi, max, kind, levels: vec![], differentials: BTreeMap::new(), free: vec![] };
        let mut first: Vec<Level> = (0..=max).map(|t| out.level(0, t)).collect();
        // The towers that do not end: 1, and v_1^a over the unit of the top cell, that is q_1^a + (q_1^a 1).
        if let Kind::Cone(a) = kind {
            let units = [(0, vec![0]), (a, vec![0, modi.chains[0].count[a]])];
            for (t, chains) in units {
                let level = &mut first[t];
                let rows = level.bits(chains.into_iter());
                let f = crate::names::last(&rows).unwrap();
                level.by_last.insert(f, (0, usize::MAX));
                level.cocycles = Bits { words: rows.len(), rows };
            }
        }
        out.free = first.iter().map(|l| vec![true; l.phi.len()]).collect();
        out.levels.push(first);
        for s in 0..modi.generators.len() - 1 {
            let d: Images = modi.generators[s + 1].iter().map(|g| g.terms.clone()).collect();
            let reduced: Vec<(Level, Kernel)> = (0..max + 1)
                .into_par_iter()
                .map(|t| {
                    let mut to = out.level(s + 1, t);
                    let d = out.matrix(s, t, &d, 0, &to);
                    let from = &out.levels[s][t];
                    if kind != Kind::Two {
                        to.reduce_boundaries(from, d);
                        return (to, vec![]);
                    }
                    let cycles = graded_reduction(from, d, &mut to);
                    (to, cycles)
                })
                .collect();
            let mut next = vec![];
            for (t, (to, cycles)) in reduced.into_iter().enumerate() {
                let level = &mut out.levels[s][t];
                level.cocycles.words = level.phi.len().div_ceil(64);
                for (e, cycle) in cycles {
                    if !level.by_last.contains_key(&e) {
                        let row = level.cocycles.rows.len() / level.cocycles.words;
                        level.by_last.insert(e, (row, level.phi[e] + 1));
                        level.cocycles.rows.extend(cycle);
                    }
                }
                next.push(to);
            }
            out.levels.push(next);
        }
        out
    }

    /// The number of chains of the bottom cell; those of the top cell come after them.
    fn bottom(&self, s: usize, t: usize) -> usize {
        self.modi.chains[s].count[t]
    }

    fn level(&self, s: usize, t: usize) -> Level {
        let by_chain = |t: usize| {
            let level = &self.names.levels[s][t];
            level.rank.iter().map(|&i| level.phi[i as usize]).collect::<Vec<_>>()
        };
        let mut phi = by_chain(t);
        if let Kind::Cone(a) = self.kind
            && t >= a
        {
            phi.extend(by_chain(t - a));
        }
        Level::sorted(&phi)
    }

    /// The map W_s -> W_{s+1} from degree t to t + shift over one of V. For the cofibre of 2 only the part that
    /// keeps the number of factors.
    fn matrix(&self, s: usize, t: usize, images: &Images, shift: usize, to: &Level) -> Bits {
        let from = self.level(s, t);
        let part = |t: usize| {
            let (a, b) = (&self.names.levels[s][t], &self.names.levels[s + 1][t + shift]);
            (a, b, self.names.matrix(s, t, images, shift, b))
        };
        let (low_from, low_to, low) = part(t);
        let mut out = Bits::new(from.phi.len(), to.phi.len());
        if out.words == 0 {
            return out;
        }
        let high = if let Kind::Cone(a) = self.kind { t.checked_sub(a).map(part) } else { None };
        let (n, m) = (self.bottom(s, t), self.bottom(s + 1, t + shift));
        out.rows.par_chunks_mut(out.words).enumerate().for_each(|(i, row)| {
            let c = from.order[i] as usize;
            let mut flip = |c: usize| {
                let j = to.rank[c] as usize;
                if self.kind != Kind::Two || to.phi[j] == from.phi[i] {
                    row[j / 64] ^= 1 << (j % 64);
                }
            };
            // q_1^a times a chain has the same number.
            let own = if c < n { c } else { c - n };
            if low.words > 0 {
                ones(low.row(low_from.rank[own] as usize)).for_each(|j| flip(low_to.order[j] as usize));
            }
            if c >= n {
                let (high_from, high_to, high) = high.as_ref().unwrap();
                if high.words > 0 {
                    for j in ones(high.row(high_from.rank[own] as usize)) {
                        flip(high_to.order[j] as usize);
                        flip(m + high_to.order[j] as usize);
                    }
                }
            }
        });
        out
    }

    /// The differentials d_r, r <= R, out of W_{s-1}, given the lift of d_s.
    pub fn add(&mut self, context: &Context, s: usize, d: &Table, stem: usize) {
        let found: Vec<(Vec<bool>, Vec<Differential>)> = (0..self.max + 1)
            .into_par_iter()
            .rev()
            .with_max_len(1)
            .map(|t| {
                let Kind::Cone(a) = self.kind else { return (vec![], context.mod_two(s, t, d)) };
                let page = context.cone_page(s, t, a, d, &self.free[t]);
                let top = t.max(40) + context.precision as usize;
                let pairs = context.differentials(&page, top);
                (page.free, pairs)
            })
            .collect();
        for (t, (free, pairs)) in found.into_iter().rev().enumerate() {
            for Differential { k, r, ends } in pairs {
                if r == 1 || k > t.max(40) || !(s..=s + stem).contains(&(2 * t + 1)) {
                    continue;
                }
                let (source, target) = ends.unwrap();
                let class = |s: usize, k: usize, chains: Vec<usize>| {
                    let level = &self.levels[s][t];
                    numbers(level, k, &level.reduce(&mut level.bits(chains.into_iter()), k))
                };
                let source = class(s - 1, k, source);
                if r == 0 && source.is_empty() {
                    continue;
                }
                // For the cofibre of 2 the cocycles of the last W_s are not known.
                let known = r == 0 || self.kind != Kind::Two || s + 1 < self.levels.len();
                let target = known.then(|| if r > 0 { class(s, k + r - 1, target) } else { vec![] });
                assert!(!source.is_empty(), "the source of a differential is not zero");
                assert!(
                    target.as_ref().is_none_or(|x| x.is_empty() == (r == 0)),
                    "the target of a differential is not zero"
                );
                self.differentials.entry((s - 1, t, k)).or_default().push((r, source, target));
            }
            if self.kind != Kind::Two {
                self.free[t] = free;
            }
        }
    }

    /// The image under the projection to the top cell of a cocycle, as a class of V.
    fn top(
        &self,
        s: usize,
        t: usize,
        k: usize,
        f: usize,
        d: &Bits,
    ) -> Option<(usize, usize, usize, Combination)> {
        let level = &self.levels[s][t];
        let cocycle = level.cocycles.row(level.by_last[&f].0);
        if let Kind::Cone(a) = self.kind {
            let t = t.checked_sub(a)?;
            let n = self.bottom(s, t + a);
            let chains = ones(cocycle).map(|i| level.order[i] as usize).filter(|&c| c >= n).map(|c| c - n);
            return Some((s, t, k, self.names.class(s, t, k, chains)));
        }
        // d of a lift is v_0 times a cocycle of V_{s+1} with one factor less.
        let (k, from, to) = (k.checked_sub(1)?, &self.names.levels[s][t], &self.names.levels[s + 1][t]);
        let mut y = vec![0u64; d.words];
        for i in ones(cocycle) {
            xor(&mut y, d.row(from.rank[level.order[i] as usize] as usize));
        }
        Some((s + 1, t, k, to.reduce(&mut y, k)))
    }

    /// Write classes.csv, bottom.csv and differentials.csv. A class is a number i, counted in its degree.
    pub fn write(&self, dir: &Path, stem: usize, max_s: usize) -> std::io::Result<()> {
        let create = |name: &str| std::fs::File::create(dir.join(name)).map(std::io::BufWriter::new);
        let (mut classes, mut bottom, mut out) =
            (create("classes.csv")?, create("bottom.csv")?, create("differentials.csv")?);
        writeln!(classes, "stem,f,weight,index,top,h0,h1,h2,h3")?;
        writeln!(bottom, "stem,f,weight,class,image")?;
        writeln!(out, "stem,f,weight,r,source,target")?;
        for s in 0..=max_s {
            let d: Images = self.modi.generators[s + 1].iter().map(|g| g.terms.clone()).collect();
            for t in s.div_ceil(2)..=(stem + s).div_euclid(2).min(self.max) {
                let (n, level, v) = (2 * t - s, &self.levels[s][t], &self.names.levels[s][t]);
                let d = if self.kind == Kind::Two && !level.towers().is_empty() {
                    self.names.matrix(s, t, &d, 0, &self.names.levels[s + 1][t])
                } else {
                    Bits::default()
                };
                let towers = level.towers();
                let maps: Vec<Option<Bits>> = (1..=PRODUCTS)
                    .map(|h| {
                        let shift = 1 << (h - 1);
                        let fits = !towers.is_empty() && s < max_s && t + shift <= self.max;
                        let to = fits.then(|| &self.levels[s + 1][t + shift])?;
                        Some(self.matrix(s, t, &self.names.maps[h - 1][s], shift, to))
                    })
                    .collect();
                for k in 0..=t.max(40) {
                    for (i, f) in level.alive(k).into_iter().enumerate() {
                        let top = self.top(s, t, k, f, &d).map(|(s, t, _, x)| self.names.sum(s, t, &x));
                        write!(classes, "{n},{},{t},{i},{}", s + k, top.unwrap_or("0".into()))?;
                        let up = level.alive(k + 1).iter().position(|&g| g == f);
                        write!(classes, ",{}", text(&up.into_iter().collect::<Vec<_>>()))?;
                        for (h, map) in maps.iter().enumerate() {
                            let product = map.as_ref().map(|map| {
                                let mut y = vec![0u64; map.words];
                                for i in ones(level.cocycles.row(level.by_last[&f].0)) {
                                    xor(&mut y, map.row(i));
                                }
                                let to = &self.levels[s + 1][t + (1 << h)];
                                text(&numbers(to, k, &to.reduce(&mut y, k)))
                            });
                            write!(classes, ",{}", product.unwrap_or("?".into()))?;
                        }
                        writeln!(classes)?;
                    }
                    for f in v.alive(k) {
                        let chains = ones(v.cocycles.row(v.by_last[&f].0)).filter(|&i| {
                            // Modulo 2 only what has no factor v_0 is left.
                            self.kind != Kind::Two || v.phi[i] == k
                        });
                        let mut y = level.bits(chains.map(|i| v.order[i] as usize));
                        let image = text(&numbers(level, k, &level.reduce(&mut y, k)));
                        writeln!(
                            bottom,
                            "{n},{},{t},{},{image}",
                            s + k,
                            self.names.term(s, t, k - v.phi[f], f)
                        )?;
                    }
                }
            }
        }
        for (&(s, t, k), rows) in &self.differentials {
            // Beyond this the ends are not in the lists above.
            if s <= max_s && (s..=s + stem).contains(&(2 * t)) {
                for (r, source, target) in rows {
                    let (n, f) = (2 * t - s, s + k);
                    writeln!(
                        out,
                        "{n},{f},{t},{r},{},{}",
                        text(source),
                        target.as_ref().map_or("?".into(), |x| text(x))
                    )?;
                }
            }
        }
        classes.flush()?;
        bottom.flush()?;
        out.flush()
    }
}

/// The numbers of the basis elements in a class of F_k.
fn numbers(level: &Level, k: usize, class: &Combination) -> Vec<usize> {
    let alive = level.alive(k);
    let mut out: Vec<usize> = class.iter().map(|(_, f)| alive.iter().position(|g| g == f).unwrap()).collect();
    out.sort();
    out
}

fn text(numbers: &[usize]) -> String {
    match numbers {
        [] => "-".into(),
        _ => numbers.iter().map(usize::to_string).collect::<Vec<_>>().join("+"),
    }
}

/// Reduce a map that keeps the number of factors: its image goes to `to`, where it is zero in homology. Returns a
/// basis of the kernel by leading terms.
fn graded_reduction(from: &Level, d: Bits, to: &mut Level) -> Kernel {
    let words = from.phi.len().div_ceil(64);
    to.cocycles.words = to.phi.len().div_ceil(64);
    let (mut sources, mut kernel): (Vec<Vec<u64>>, _) = (vec![], vec![]);
    for e in 0..from.phi.len() {
        let mut source = vec![0u64; words];
        source[e / 64] = 1 << (e % 64);
        let mut y = if d.words > 0 { d.row(e).to_vec() } else { vec![] };
        loop {
            let Some(f) = crate::names::last(&y) else {
                kernel.push((e, source));
                break;
            };
            if let Some(&(row, _)) = to.by_last.get(&f) {
                xor(&mut y, to.cocycles.row(row));
                xor(&mut source, &sources[row]);
                continue;
            }
            to.by_last.insert(f, (sources.len(), to.phi[f]));
            to.cocycles.rows.extend(y);
            sources.push(source);
            break;
        }
    }
    kernel
}
