//! The comparison of the named classes with a minimal resolution over the C-motivic Steenrod algebra modulo tau.
//!
//! Modulo tau the dual Steenrod algebra is P[xi_1, xi_2, ...] (x) E[tau_0, tau_1, ...]. Let C be the resolution over
//! P that this program uses, and K the dual of the Koszul complex E[tau_i] (x) F_2[v_i], d tau_i = v_i. Then
//! D = C (x) K with the diagonal action is a free resolution, and Hom(D, F_2) is the E_1-page. D has an explicit
//! contraction, so a chain map R -> D from any free resolution R is found generator by generator. See NOTE.md, 8.
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    io::{BufReader, Read, Write},
    path::Path,
    time::Instant,
};

use rayon::prelude::*;

use crate::{
    modi::{ModI, product},
    mono::{Exp, Monomials, VARS, var_degree},
    names::{Names, coaction, ones},
};

/// A generator of the given resolution R modulo tau, with its differential.
struct Source {
    degree: usize,
    weight: usize,
    /// For each target generator: the terms tau(E) xi(R).
    blocks: Vec<(usize, Vec<(u8, Exp)>)>,
}

/// The classical Milnor basis Sq(r_1, r_2, ...) of each degree in the order of the program sseq.
fn milnor_basis(max: usize) -> Vec<Vec<[u8; 8]>> {
    let mut table: Vec<Vec<[u8; 8]>> = vec![vec![[0; 8]]];
    for d in 1..=max {
        let mut row = vec![];
        for i in (0..8).take_while(|&i| (2 << i) - 1 <= d) {
            for old in &table[d + 1 - (2 << i)] {
                if old[i + 1..].iter().any(|&x| x > 0) {
                    break;
                }
                let mut new = *old;
                new[i] += 1;
                row.push(new);
            }
        }
        table.push(row);
    }
    table
}

/// Read the generators of degree at most `max` from the file of `cmot`.
fn read(path: &Path, max: usize) -> std::io::Result<Vec<Vec<Source>>> {
    fn number(file: &mut impl Read) -> std::io::Result<u32> {
        let mut b = [0; 4];
        file.read_exact(&mut b)?;
        Ok(u32::from_le_bytes(b))
    }
    type Raw = (usize, Source, Vec<(usize, usize, Vec<u8>)>);
    let basis = milnor_basis(max);
    let mut file = BufReader::with_capacity(1 << 20, std::fs::File::open(path)?);
    let mut out: Vec<Vec<Source>> = vec![];
    let mut pending: Vec<Raw> = vec![];
    loop {
        let (s, degree) = (number(&mut file)?, number(&mut file)?);
        if s != u32::MAX {
            let (weight, count) = (number(&mut file)? as usize, number(&mut file)?);
            let mut raw = vec![];
            for _ in 0..count {
                let g = number(&mut file)? as usize;
                let (top, low) = (number(&mut file)? as usize, number(&mut file)? as usize);
                let mut bytes = vec![0; 2 * (top + low)];
                file.read_exact(&mut bytes)?;
                raw.push((g, top, bytes));
            }
            if degree as usize <= max {
                pending.push((s as usize, Source { degree: degree as usize, weight, blocks: vec![] }, raw));
            }
            continue;
        }
        if degree == u32::MAX {
            // `cmot` was started again here: what it wrote since the last complete degree is void.
            pending.clear();
            continue;
        }
        let (now, later): (Vec<Raw>, Vec<Raw>) =
            pending.into_iter().partition(|x| x.1.degree <= degree as usize);
        pending = later;
        let mut places = vec![];
        for (s, source, raw) in now {
            if out.len() <= s {
                out.resize_with(s + 1, Vec::new);
            }
            places.push((s, out[s].len(), raw));
            out[s].push(source);
        }
        for (s, place, raw) in places {
            let (degree, weight) = (out[s][place].degree, out[s][place].weight);
            for (g, top, bytes) in raw {
                let from = &out[s - 1][g];
                let mut kept = vec![];
                for (n, b) in bytes.chunks(2).enumerate() {
                    let r = &basis[degree - from.degree][u16::from_le_bytes([b[0], b[1]]) as usize];
                    let own: usize = (0..8)
                        .map(|j| (r[j] >> 1) as usize * ((2 << j) - 1) + (r[j] & 1) as usize * ((1 << j) - 1))
                        .sum();
                    // The terms after the first `top` ones have a factor tau.
                    assert_eq!(from.weight + own == weight, n < top, "the order of the Milnor basis");
                    if n < top {
                        let e = (0..8).filter(|&j| r[j] & 1 == 1).fold(0u8, |e, j| e | 1 << j);
                        kept.push((e, std::array::from_fn(|j| r[j] >> 1)));
                    }
                }
                if !kept.is_empty() {
                    out[s][place].blocks.push((g, kept));
                }
            }
        }
        if degree as usize >= max {
            return Ok(out);
        }
    }
}

/// A basis element of K: the exponents of v_0, v_1, ... and the set of the tau_i. Each is dual to a monomial.
type Koszul = ([u8; VARS + 1], u8);

const ONE: Koszul = ([0; VARS + 1], 0);

fn koszul_degree(y: &Koszul) -> usize {
    (0..=VARS).map(|i| (y.0[i] as usize + (y.1 as usize >> i & 1)) * ((2 << i) - 1)).sum()
}

/// The number of factors v_i.
fn power(y: &Koszul) -> usize {
    y.0.iter().map(|&x| x as usize).sum()
}

/// The contraction of tau(E) xi(R) (c (x) y): calls `out(R', z)` for the terms xi(R - R') c (x) z.
///
/// The action on K is dual to the coaction tau_n -> tau_n (x) 1 + sum xi_{n-i}^{2^i} (x) tau_i, v_n -> sum xi_{n-i}^{2^i} (x) v_i.
/// The contraction of K is tau_n -> v_n for the first n that occurs, if tau_n does, and otherwise zero; 1 is kept,
/// for the contraction of C. Equal terms may come more than once.
fn act(exterior: u8, r: &Exp, y: &Koszul, out: &mut impl FnMut(&Exp, Koszul)) {
    struct State {
        first: usize,
        /// What is left of R.
        left: Exp,
        to: Koszul,
    }
    /// Each tau_i of y comes from a different tau_n outside E.
    fn odd(i: usize, y: &Koszul, x: &mut State, r: &Exp, out: &mut impl FnMut(&Exp, Koszul)) {
        if i > VARS || y.1 >> i == 0 {
            x.first = x.to.1.trailing_zeros() as usize;
            if x.to.1 == 0 {
                // No tau is left, so only 1 survives.
                if *y == ONE {
                    out(&[0; VARS], ONE);
                }
                return;
            }
            return even(0, VARS, y.0[0], y, x, r, out);
        }
        if y.1 >> i & 1 == 0 {
            return odd(i + 1, y, x, r, out);
        }
        for n in (i..8).filter(|&n| x.to.1 >> n & 1 == 0).collect::<Vec<_>>() {
            let cost = 1 << i;
            if n > i {
                if x.left[n - i - 1] < cost {
                    continue;
                }
                x.left[n - i - 1] -= cost;
            }
            x.to.1 |= 1 << n;
            odd(i + 1, y, x, r, out);
            x.to.1 &= !(1 << n);
            if n > i {
                x.left[n - i - 1] += cost;
            }
        }
    }
    /// The exponent of v_i is a sum over n >= i; the parts that go to one v_n have disjoint bits.
    fn even(
        i: usize,
        n: usize,
        rest: u8,
        y: &Koszul,
        x: &mut State,
        r: &Exp,
        out: &mut impl FnMut(&Exp, Koszul),
    ) {
        if n == i || rest == 0 {
            if rest & x.to.0[i] != 0 || rest > 0 && i < x.first {
                return;
            }
            x.to.0[i] |= rest;
            if i == VARS {
                let mut z = x.to;
                z.1 &= z.1 - 1;
                z.0[x.first] += 1;
                out(&std::array::from_fn(|j| r[j] - x.left[j]), z);
            } else {
                even(i + 1, VARS, y.0[i + 1], y, x, r, out);
            }
            x.to.0[i] &= !rest;
            return;
        }
        even(i, n - 1, rest, y, x, r, out);
        if n < x.first {
            return;
        }
        for part in 1..=rest.min(x.left[n - i - 1] >> i) {
            if part & x.to.0[n] == 0 {
                x.to.0[n] |= part;
                x.left[n - i - 1] -= part << i;
                even(i, n - 1, rest - part, y, x, r, out);
                x.left[n - i - 1] += part << i;
                x.to.0[n] &= !part;
            }
        }
    }
    let mut x = State { first: 0, left: *r, to: ([0; VARS + 1], exterior) };
    odd(0, y, &mut x, r, out);
}

/// An element of D of one degree: for each basis element of K a vector of C.
type Element = Vec<(Koszul, Vec<u64>)>;

/// Products xi(R) t(F) of monomials of two degrees: the terms of number i are `terms[ends[i]..ends[i + 1]]`.
struct Products {
    ends: Vec<u32>,
    terms: Vec<u16>,
}

struct Complex<'a> {
    monos: &'a Monomials,
    modi: &'a ModI,
    left: Vec<Vec<Products>>,
}

impl Complex<'_> {
    /// The contraction of sum a g' for the differential of one generator of filtration f and degree t.
    fn lift(&self, f: usize, source: &Source, known: &[(usize, Element)]) -> Element {
        let mut sum: HashMap<Koszul, Vec<u64>> = HashMap::new();
        for (g, terms) in &source.blocks {
            let (from_degree, element) = &known[*g];
            for (y, c) in element {
                let s = f - 1 - power(y);
                let m = (from_degree - koszul_degree(y)) / 2;
                let chains = &self.modi.chains[s];
                // What acts on c, by the result in K; equal terms cancel.
                let mut todo: HashSet<(Koszul, Exp)> = HashSet::new();
                for (e, r) in terms {
                    act(*e, r, y, &mut |used, z| {
                        let x = (z, std::array::from_fn(|i| r[i] - used[i]));
                        if !todo.remove(&x) {
                            todo.insert(x);
                        }
                    });
                }
                for (z, r) in todo {
                    let up = (0..VARS).map(|i| r[i] as usize * var_degree(i)).sum::<usize>();
                    let r = self.monos.find(&r);
                    let out = sum.entry(z).or_insert_with(|| vec![0; chains.count[m + up].div_ceil(64)]);
                    for c in ones(c) {
                        let x = chains.generator[c] as usize;
                        let n = m - self.modi.generators[s][x].degree;
                        let table = &self.left[up][n];
                        let i = r * self.monos.count(n) + chains.rest[c] as usize;
                        for &k in &table.terms[table.ends[i] as usize..table.ends[i + 1] as usize] {
                            let c = chains.position[x][k as usize] as usize;
                            out[c / 64] ^= 1 << (c % 64);
                        }
                    }
                }
            }
        }
        // The part c (x) 1 is a cycle of C; the contraction of C is a solution of d x = c.
        if let Some(mut c) = sum.remove(&ONE)
            && c.iter().any(|&x| x != 0)
        {
            let x = self.modi.solvers[f][source.degree / 2].solve(&mut c).expect("a cycle of C bounds");
            sum.insert(ONE, x);
        }
        let mut out: Element = sum.into_iter().filter(|(_, c)| c.iter().any(|&x| x != 0)).collect();
        out.sort();
        out
    }
}

/// The products xi(R) t(F) in terms of the t(G), where the t_n are the conjugates of the xi_n.
fn products(monos: &Monomials, max: usize) -> Vec<Vec<Products>> {
    type Polynomial = HashMap<Exp, ()>;
    fn toggle(p: &mut Polynomial, e: Exp) {
        if p.remove(&e).is_none() {
            p.insert(e, ());
        }
    }
    // t_n = sum_{i < n} xi_{n-i}^{2^i} t_i.
    let mut t: Vec<Vec<Exp>> = vec![vec![[0; VARS]]];
    for n in 1..=VARS {
        let mut p = Polynomial::new();
        if var_degree(n - 1) <= max {
            for (i, ti) in t.iter().enumerate() {
                for e in ti {
                    let mut e = *e;
                    e[n - i - 1] += 1 << i;
                    toggle(&mut p, e);
                }
            }
        }
        t.push(p.into_keys().collect());
    }
    // By degree: for each t^F its polynomial in the xi; then the transpose.
    let mut powers: HashMap<Exp, Vec<Exp>> = HashMap::from([([0; VARS], vec![[0; VARS]])]);
    let mut change: Vec<Vec<Vec<u32>>> = vec![];
    for d in 0..=max {
        let mut row = vec![vec![]; monos.count(d)];
        for (k, f) in monos.list[d].iter().enumerate() {
            if d > 0 {
                let i = (0..VARS).find(|&i| f[i] > 0).unwrap();
                let mut less = *f;
                less[i] -= 1;
                let mut p = Polynomial::new();
                for a in &powers[&less] {
                    for b in &t[i + 1] {
                        toggle(&mut p, std::array::from_fn(|j| a[j] + b[j]));
                    }
                }
                powers.insert(*f, p.into_keys().collect());
            }
            for e in &powers[f] {
                row[monos.find(e)].push(k as u32);
            }
        }
        change.push(row);
    }
    (0..=max)
        .into_par_iter()
        .map(|m| {
            (0..max + 1 - m)
                .map(|n| {
                    let (mut ends, mut all) = (vec![0], vec![]);
                    for terms in &change[m] {
                        for f in &monos.list[n] {
                            let mut p: Vec<u16> = vec![];
                            for &e in terms {
                                product(&monos.list[m][e as usize], f, &mut |g| {
                                    p.push(monos.find(&g) as u16)
                                });
                            }
                            p.sort();
                            for run in p.chunk_by(|a, b| a == b) {
                                if run.len() % 2 == 1 {
                                    all.push(run[0]);
                                }
                            }
                            ends.push(all.len() as u32);
                        }
                    }
                    all.shrink_to_fit();
                    Products { ends, terms: all }
                })
                .collect()
        })
        .collect()
}

/// Write, for each named class with stem + filtration <= `max`, the generators of the resolution in `file` on which it is not zero.
/// The degrees (stem, filtration, weight) in a file with one of them per line.
pub fn degrees(path: &Path) -> std::io::Result<HashSet<(usize, usize, usize)>> {
    let bad = |line: &str| std::io::Error::other(format!("not STEM,F,WEIGHT: {line}"));
    std::fs::read_to_string(path)?
        .lines()
        .map(|line| {
            let x: Vec<usize> = line.split(',').filter_map(|x| x.trim().parse().ok()).collect();
            if let [n, f, w] = x[..] { Ok((n, f, w)) } else { Err(bad(line)) }
        })
        .collect()
}

/// The generators in the wanted degrees, and those that their lifts need: the ones in the boundary of a needed one.
fn needed(source: &[Vec<Source>], wanted: &HashSet<(usize, usize, usize)>) -> Vec<Vec<bool>> {
    let mut need: Vec<Vec<bool>> = source
        .iter()
        .enumerate()
        .map(|(f, list)| list.iter().map(|x| wanted.contains(&(x.degree - f, f, x.weight))).collect())
        .collect();
    for f in (1..source.len()).rev() {
        for (g, x) in source[f].iter().enumerate() {
            if need[f][g] {
                x.blocks.iter().for_each(|(from, _)| need[f - 1][*from] = true);
            }
        }
    }
    need
}

/// If `wanted` is given, only the classes in these degrees are compared, and only what they need is computed.
pub fn compare(
    monos: &Monomials,
    modi: &ModI,
    names: &Names,
    file: &Path,
    max: usize,
    out: &Path,
    wanted: Option<&HashSet<(usize, usize, usize)>>,
) -> std::io::Result<()> {
    let start = Instant::now();
    let source = read(file, max)?;
    assert!(monos.count(max / 2) <= 1 << 16);
    let complex = Complex { monos, modi, left: products(monos, max / 2) };
    eprintln!(
        "{} generators, {} terms of products, {:.1} s",
        source.iter().map(Vec::len).sum::<usize>(),
        complex.left.iter().flatten().map(|x| x.terms.len()).sum::<usize>(),
        start.elapsed().as_secs_f64()
    );
    let need = wanted.map(|wanted| needed(&source, wanted));
    if let Some(need) = &need {
        eprintln!("{} of them are needed", need.iter().flatten().filter(|x| **x).count());
    }
    let mut known: Vec<Vec<(usize, Element)>> = source.iter().map(|_| vec![]).collect();
    let mut unit = vec![0; modi.chains[0].count[0].div_ceil(64)];
    unit[0] = 1;
    known[0].push((0, vec![(ONE, unit)]));
    for t in 1..=max {
        let now = Instant::now();
        let mut work: Vec<(usize, usize)> = vec![];
        for (f, list) in source.iter().enumerate().skip(1) {
            work.extend((0..list.len()).filter(|&g| list[g].degree == t).map(|g| (f, g)));
        }
        let found: Vec<Element> = work
            .par_iter()
            .with_max_len(1)
            .map(|&(f, g)| match &need {
                Some(need) if !need[f][g] => vec![],
                _ => complex.lift(f, &source[f][g], &known[f - 1]),
            })
            .collect();
        let size: usize = found.iter().flatten().map(|(_, c)| c.len()).sum();
        for ((f, g), element) in work.into_iter().zip(found) {
            assert_eq!(known[f].len(), g);
            known[f].push((t, element));
        }
        eprintln!(
            "t {t}: {:.2} s, {} kB, total {:.1} s",
            now.elapsed().as_secs_f64(),
            size / 128,
            start.elapsed().as_secs_f64()
        );
    }
    // The value of the class of a cocycle on each generator of its degree.
    let mut out = std::io::BufWriter::new(std::fs::File::create(out)?);
    writeln!(out, "stem,f,weight,class,generators")?;
    let mut groups: BTreeMap<(usize, usize, usize), Vec<usize>> = BTreeMap::new();
    for (f, list) in source.iter().enumerate() {
        for (g, x) in list.iter().enumerate() {
            let degree = (x.degree - f, f, x.weight);
            if wanted.is_none_or(|w| w.contains(&degree)) {
                groups.entry(degree).or_default().push(g);
            }
        }
    }
    let first = |f: usize, t: usize| source[f].partition_point(|x| x.degree < t);
    let mut singular = 0;
    let count = groups.len();
    for ((n, f, w), list) in groups {
        let s = 2 * w - n;
        let k = f - s;
        let classes = names.classes(s, w, k);
        let values: Vec<HashMap<Koszul, &Vec<u64>>> =
            list.iter().map(|&g| known[f][g].1.iter().map(|(y, c)| (*y, c)).collect()).collect();
        let mut rows: Vec<u64> = vec![];
        for (name, cocycle) in &classes {
            let mut value = vec![false; list.len()];
            for &c in cocycle {
                let x = modi.chains[s].generator[c] as usize;
                let e = modi.chains[s].exponent(monos, &modi.generators[s], c, w);
                coaction(&e, &mut |t, q| {
                    let used: usize = q.iter().map(|&x| x as usize).sum();
                    let mut v = [0; VARS + 1];
                    v[0] = (k - used) as u8;
                    v[1..].copy_from_slice(q);
                    let c = modi.chains[s].position[x][monos.find(t)] as usize;
                    for (value, element) in value.iter_mut().zip(&values) {
                        *value ^= element.get(&(v, 0)).is_some_and(|b| b[c / 64] >> (c % 64) & 1 == 1);
                    }
                });
            }
            let on: Vec<usize> = (0..list.len()).filter(|&i| value[i]).collect();
            rows.push(on.iter().map(|i| 1 << i).sum());
            let names: Vec<String> = on.iter().map(|&i| (list[i] - first(f, n + f)).to_string()).collect();
            writeln!(out, "{n},{f},{w},{name},{}", names.join("+"))?;
        }
        let mut rank = 0;
        while let Some(x) = rows.pop() {
            if x != 0 {
                rank += 1;
                rows.iter_mut().filter(|y| **y >> x.trailing_zeros() & 1 == 1).for_each(|y| *y ^= x);
            }
        }
        if rank != list.len() || classes.len() != list.len() {
            singular += 1;
            if singular < 10 {
                eprintln!(
                    "not an isomorphism at {:?}: {} classes, {} generators, rank {rank}",
                    (n, f, w),
                    classes.len(),
                    list.len()
                );
            }
        }
    }
    eprintln!("{count} degrees, {singular} without an isomorphism, {:.1} s", start.elapsed().as_secs_f64());
    out.flush()?;
    if singular > 0 {
        return Err(std::io::Error::other("the comparison is not an isomorphism"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The start of the resolution over the C-motivic Steenrod algebra, computed by `cmot`.
    #[test]
    fn isomorphism() {
        let max = 40;
        let monos = Monomials::new(max / 2);
        let modi = ModI::new(&monos, max / 2 + 1);
        let names = Names::new(&monos, &modi);
        let file = Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/data/motivic-resolution-40.bin"));
        let out = std::env::temp_dir().join(format!("algnov-chain-map-{}", std::process::id()));
        compare(&monos, &modi, &names, file, max, &out, None).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        // Some degrees alone: the same lines.
        let some = HashSet::from([(20, 4, 12), (15, 1, 8), (18, 4, 10), (30, 6, 16)]);
        compare(&monos, &modi, &names, file, max, &out, Some(&some)).unwrap();
        let part = std::fs::read_to_string(&out).unwrap();
        let chosen = |x: &&str| some.iter().any(|(n, f, w)| x.starts_with(&format!("{n},{f},{w},")));
        assert!(part.lines().count() > 3);
        assert!(part.lines().skip(1).eq(text.lines().filter(chosen)));
        std::fs::remove_file(&out).unwrap();
        // h_0, h_1 and h_2 in the only degrees where they can be.
        for line in ["0,1,0,v0 [0-0],0", "1,1,1,[1-0],0", "3,1,2,[1-1],0"] {
            assert!(text.lines().any(|x| x == line), "{line}");
        }
    }
}
