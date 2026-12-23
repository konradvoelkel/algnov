//! The groups Ext_Γ^{s,2t}(BP_*, BP_*) themselves, with the multiplications by 2, eta, nu and sigma, not only their
//! filtration quotients. By Gheorghe, Wang and Xu they are the homotopy groups of the cofibre of tau. See NOTE.md, section 10.
use rayon::prelude::*;

use crate::{
    lift::{Context, Table},
    matrix::{Int, mask},
    names::{Names, ones},
};

/// A cocycle in the basis v^J x, right modulo I^adic and so modulo 2^bits, whose class has order 2^exponent.
struct Cocycle {
    row: Vec<Int>,
    exponent: u32,
    bits: u32,
    adic: u32,
}

/// The image of d in one degree, as a basis of the cocycles in echelon form.
struct Cocycles {
    /// The number of factors |K| of each basis element.
    phi: Vec<usize>,
    /// The pivots; each row is zero at the pivots before it.
    pivots: Vec<usize>,
    basis: Vec<Cocycle>,
    /// The first so many are boundaries whose leading forms need no comparison.
    clean: usize,
}

/// The factors: name, degree t, and y in L with d(y) the class in Ext^1, as terms (coefficient, exponent of q_2)
/// with the power of q_1 that the degree leaves.
type Factor = (&'static str, usize, &'static [(Int, usize)]);
const FACTORS: [Factor; 3] = [("eta", 1, &[(1, 0)]), ("nu", 2, &[(1, 0)]), ("sigma", 4, &[(1, 0), (2, 1)])];

/// One group, a sum of cyclic groups of order 2^e.
pub struct Group {
    pub s: usize,
    pub t: usize,
    pub exponents: Vec<u32>,
    /// Classes (power k of I, coordinates) such that F^k is spanned by the 2^{k-j} x for (j, x) in the list, j <= k,
    /// and the (j, x) with j > k.
    pub filtered: Vec<(usize, Vec<Int>)>,
    /// For each of these its leading form in E_2. If that is zero or a target of a differential, the class has a
    /// higher filtration than k, and others in the list say which.
    pub detected: Vec<String>,
    /// For each factor the images of the generators in the coordinates of the target; none if out of range.
    pub products: Vec<Option<Vec<Vec<Int>>>>,
    generators: Vec<Cocycle>,
}

fn odd_inverse(x: Int) -> Int {
    (0..6).fold(x, |y, _| y.wrapping_mul((2 as Int).wrapping_sub(x.wrapping_mul(y))))
}

fn subtract(row: &mut [Int], c: Int, other: &[Int]) {
    if c != 0 {
        row.iter_mut().zip(other).for_each(|(o, &x)| *o = o.wrapping_sub(c.wrapping_mul(x)));
    }
}

fn clear(left: &mut [Vec<Int>], row: &[Int], f: usize) {
    let c = odd_inverse(row[f]);
    left.par_iter_mut().with_min_len(1 + (1 << 16) / row.len()).for_each(|other| {
        if other[f] != 0 {
            let c = other[f].wrapping_mul(c);
            other.iter_mut().zip(row).for_each(|(o, &x)| *o = o.wrapping_sub(c.wrapping_mul(x)));
        }
    });
}

/// Echelon form by pivots of the least valuation. `rank` is the rank of d, known beforehand: that so many pivots have
/// a valuation below the precision proves the orders.
fn cocycles(rows: &[usize], phi: Vec<usize>, mut m: Vec<Int>, rank: usize, precision: u32) -> Cocycles {
    let width = phi.len();
    let loss = phi.iter().max().unwrap_or(&0).saturating_sub(*rows.iter().min().unwrap_or(&0)) as u32;
    assert!(loss < precision, "the precision is too small for the groups");
    let bits = precision - loss;
    for (row, &j) in m.chunks_exact_mut(width.max(1)).zip(rows) {
        for (x, &k) in row.iter_mut().zip(&phi) {
            *x = if j >= k { *x << (j - k) } else { *x >> (k - j) };
        }
    }
    let mut left: Vec<Vec<Int>> = m.chunks_exact(width.max(1)).map(<[Int]>::to_vec).collect();
    let mut from = rows.to_vec();
    let (mut pivots, mut basis) = (vec![], vec![]);
    let mut exponent = 0;
    // First the units that keep the power of I: such a row d(e) = unit f + ... starts with f, and every other row is
    // zero at f, so its leading form is independent of all others.
    let mut i = 0;
    while i < left.len() {
        let j = from[i];
        let Some(f) = (0..width).find(|&f| phi[f] == j && left[i][f] & 1 == 1) else {
            i += 1;
            continue;
        };
        let row = left.swap_remove(i);
        from.swap_remove(i);
        clear(&mut left, &row, f);
        pivots.push(f);
        basis.push(Cocycle { row, exponent, bits, adic: precision });
        // The row put in this place is still to be looked at; those before may have new units, which do no harm.
    }
    let clean = basis.len();
    while basis.len() < rank {
        assert!(exponent < bits, "the precision does not determine a group");
        // All entries are even multiples of 2^{exponent - 1}, and have been divided by it.
        let mut i = 0;
        while i < left.len() {
            let Some(f) = left[i].iter().position(|&x| x & 1 == 1) else {
                i += 1;
                continue;
            };
            let row = left.swap_remove(i);
            clear(&mut left, &row, f);
            // The rows before i have only even entries, and so has the change to them.
            pivots.push(f);
            basis.push(Cocycle { row, exponent, bits: bits - exponent, adic: precision - exponent });
        }
        left.iter_mut().flatten().for_each(|x| *x >>= 1);
        exponent += 1;
    }
    assert!(basis.len() == rank && left.is_empty(), "the rank of d is wrong");
    Cocycles { phi, pivots, basis, clean }
}

impl Cocycles {
    /// The class of a cocycle that is right modulo 2^bits, in the coordinates of the generators.
    fn class(&self, mut w: Vec<Int>, bits: u32) -> Vec<Int> {
        let mut out = vec![];
        let valid = self.basis.iter().map(|y| y.bits).min().unwrap_or(bits).min(bits);
        for (&f, y) in self.pivots.iter().zip(&self.basis) {
            let c = w[f].wrapping_mul(odd_inverse(y.row[f])) & mask(valid);
            subtract(&mut w, c, &y.row);
            if y.exponent > 0 {
                assert!(valid >= y.exponent, "the precision does not determine a product");
                out.push(c & mask(y.exponent));
            }
        }
        assert!(w.iter().all(|&x| x & mask(valid) == 0), "a product is not a cocycle");
        out
    }

    /// A basis of the cocycles whose leading forms are independent over F_2[v_0]: see [`Group::filtered`].
    fn filtered(&self) -> Vec<(usize, Vec<Int>, Vec<usize>)> {
        let generators: Vec<usize> = (0..self.basis.len()).filter(|&i| self.basis[i].exponent > 0).collect();
        let words = self.phi.len().div_ceil(64);
        // The coefficient of v^K is right modulo 2^{adic - |K|}, so a power of I below adic is certain.
        let leading = |row: &[Int], adic: u32| {
            let at = |x: Int, k: usize| {
                if x & mask((adic as usize).saturating_sub(k) as u32) == 0 {
                    usize::MAX
                } else {
                    k + x.trailing_zeros() as usize
                }
            };
            let k = row.iter().zip(&self.phi).map(|(&x, &k)| at(x, k)).min().unwrap();
            assert!(k < usize::MAX, "the precision does not determine a filtration");
            let mut form = vec![0u64; words];
            for (c, (&x, &p)) in row.iter().zip(&self.phi).enumerate() {
                if at(x, p) == k {
                    form[c / 64] |= 1 << (c % 64);
                }
            }
            (k, form)
        };
        // (power of I, row, coordinates, bits)
        type Waiting = (Vec<Int>, Vec<Int>, u32);
        let mut waiting: Vec<Vec<Waiting>> = vec![];
        let put = |waiting: &mut Vec<Vec<_>>, k: usize, x| {
            if waiting.len() <= k {
                waiting.resize_with(k + 1, Vec::new);
            }
            waiting[k].push(x);
        };
        for (i, y) in self.basis.iter().enumerate().skip(self.clean) {
            let coordinates = generators.iter().map(|&g| (g == i) as Int).collect();
            put(&mut waiting, leading(&y.row, y.adic).0, (y.row.clone(), coordinates, y.adic));
        }
        // (first bit, k, form, row, coordinates), the forms reduced by the earlier ones.
        type Done = (usize, usize, Vec<u64>, Vec<Int>, Vec<Int>, u32);
        let mut done: Vec<Done> = vec![];
        let mut k = 0;
        while k < waiting.len() {
            while let Some((mut row, mut coordinates, mut bits)) = waiting[k].pop() {
                let (now, mut form) = leading(&row, bits);
                assert_eq!(now, k);
                for (first, j, other, other_row, other_coordinates, other_bits) in &done {
                    if form[first / 64] >> (first % 64) & 1 == 1 {
                        form.iter_mut().zip(other).for_each(|(a, b)| *a ^= b);
                        let c = (1 as Int) << (k - j);
                        subtract(&mut row, c, other_row);
                        subtract(&mut coordinates, c, other_coordinates);
                        bits = bits.min(*other_bits);
                    }
                }
                match form.iter().position(|&x| x != 0) {
                    Some(w) => {
                        let first = w * 64 + form[w].trailing_zeros() as usize;
                        done.push((first, k, form, row, coordinates, bits));
                    }
                    None => {
                        let to = leading(&row, bits).0;
                        assert!(to > k);
                        put(&mut waiting, to, (row, coordinates, bits));
                    }
                }
            }
            k += 1;
        }
        let order = |x: Vec<Int>| -> Vec<Int> {
            x.into_iter().zip(&generators).map(|(x, &g)| x & mask(self.basis[g].exponent)).collect()
        };
        let mut out: Vec<_> =
            done.into_iter().map(|(_, k, form, _, x, _)| (k, order(x), ones(&form).collect())).collect();
        out.retain(|(_, x, _)| x.iter().any(|&x| x != 0));
        out.sort();
        out
    }
}

impl Context<'_> {
    /// The groups in cohomological degree s >= 1 in the stems up to `stem`, by the degree t. The products of the groups
    /// before are filled in.
    pub fn groups(
        &self,
        s: usize,
        d: &Table,
        stem: usize,
        before: &mut [Group],
        free: &mut [Vec<bool>],
        names: &Names,
    ) -> Vec<Group> {
        let (generators, chains) = (&self.modi.generators, &self.modi.chains);
        let degrees: Vec<usize> = (1..d.len()).collect(); // the later steps need the pivots of all
        let dimension = |i: usize, t: usize| chains[i].count[t];
        type Images = Vec<(usize, usize, Vec<Vec<Int>>)>;
        let old = &*free;
        let found: Vec<(Group, Images, Vec<bool>)> = degrees
            .into_par_iter()
            .rev()
            .with_max_len(1)
            .map(|t| {
                let (rows, columns, m) = self.matrix(s, t, d, &vec![true; dimension(s - 1, t)]);
                let width = columns.len();
                // The complex is acyclic over Q in degrees t > 0.
                let rank = (0..s).rev().enumerate().fold(0, |sum, (i, j)| {
                    if i % 2 == 0 { sum + dimension(j, t) as i64 } else { sum - dimension(j, t) as i64 }
                });
                let known =
                    self.precision - columns.iter().max().map_or(0, |&k| k as u32).min(self.precision - 1);
                // A cocycle that has a unit at f makes d(f) a combination of the others.
                let keep: Vec<usize> = (0..rows.len()).filter(|&i| old[t][i]).collect();
                let part = keep.iter().flat_map(|&i| &m[i * width..][..width]).copied().collect();
                let rows: Vec<usize> = keep.iter().map(|&i| rows[i]).collect();
                assert!(rows.len() == rank as usize, "the pivots of the last step are wrong");
                let cocycles = cocycles(&rows, columns, part, rank as usize, self.precision);
                let mut free = vec![true; width];
                cocycles.pivots.iter().for_each(|&f| free[f] = false);
                let mut images = vec![];
                for (b, group) in before.iter().enumerate() {
                    for (f, &(_, degree, factor)) in FACTORS.iter().enumerate() {
                        if group.t + degree != t || 2 * t > stem + s || group.generators.is_empty() {
                            continue;
                        }
                        let image = |z: &Cocycle| {
                            let mut w = vec![0 as Int; width];
                            for (i, &x) in z.row.iter().enumerate().filter(|(_, x)| **x != 0) {
                                let (g, rest) =
                                    (chains[s - 1].generator[i] as usize, chains[s - 1].rest[i] as usize);
                                let m0 = group.t - generators[s - 1][g].degree;
                                let phi = self.monos.list[m0][rest].iter().map(|&e| e as u32).sum::<u32>();
                                for &(c, twos) in factor {
                                    // Multiplication by q_1 does not change the number of a chain.
                                    let to =
                                        if twos == 0 { rest } else { self.monos.times[1][m0][rest] as usize };
                                    let row = chains[s - 1].position[g][to] as usize;
                                    let c = x.wrapping_shl(phi).wrapping_mul(c).wrapping_neg();
                                    if phi < Int::BITS {
                                        subtract(&mut w, c, &m[row * width..][..width]);
                                    }
                                }
                            }
                            for (x, &k) in w.iter_mut().zip(&cocycles.phi) {
                                let x_bits = *x & mask(self.precision);
                                *x = x_bits >> k;
                            }
                            // d(y e) for e in BP_* (x) X lies in 2^{-degree} BP_* (x) X.
                            cocycles.class(w, known.min(z.bits.saturating_sub(degree as u32)))
                        };
                        images.push((b, f, group.generators.iter().map(image).collect()));
                    }
                }
                let wanted = (s..=stem + s).contains(&(2 * t));
                let found = if wanted { cocycles.filtered() } else { vec![] };
                let class = |(k, _, form): &(usize, _, Vec<usize>)| {
                    let sum = names.class(s, t, *k, form.iter().copied());
                    names.sum(s, t, &sum)
                };
                let detected = found.iter().map(class).collect();
                let filtered = found.into_iter().map(|(k, x, _)| (k, x)).collect();
                let generators: Vec<Cocycle> =
                    cocycles.basis.into_iter().filter(|y| wanted && y.exponent > 0).collect();
                let exponents = generators.iter().map(|y| y.exponent).collect();
                (
                    Group {
                        s,
                        t,
                        exponents,
                        filtered,
                        detected,
                        products: vec![None; FACTORS.len()],
                        generators,
                    },
                    images,
                    free,
                )
            })
            .collect();
        let mut out = vec![];
        for (group, images, now) in found {
            free[group.t] = now;
            for (b, f, image) in images {
                before[b].products[f] = Some(image);
            }
            if !group.exponents.is_empty() {
                out.push(group);
            }
        }
        before.iter_mut().for_each(|group| group.generators = vec![]);
        out
    }
}

impl Group {
    /// The length of F^k/F^{k+1} for each k, from the order of F^k: the sum over the filtered basis.
    pub fn line(&self) -> String {
        let vector = |x: &Vec<Int>| x.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ");
        let list = |xs: &[Vec<Int>]| xs.iter().map(vector).collect::<Vec<_>>().join(";");
        let exponents = self.exponents.iter().map(|e| e.to_string()).collect::<Vec<_>>().join(" ");
        let filtered: Vec<String> =
            self.filtered.iter().map(|(k, x)| format!("{}:{}", self.s + k, vector(x))).collect();
        let products: Vec<String> =
            self.products.iter().map(|p| p.as_ref().map_or("?".into(), |p| list(p))).collect();
        format!(
            "{},{},{},{exponents},{},{},{}",
            2 * self.t - self.s,
            self.s,
            self.t,
            filtered.join(";"),
            products.join(","),
            self.detected.join(";")
        )
    }

    pub fn header() -> String {
        let names: Vec<&str> = FACTORS.iter().map(|f| f.0).collect();
        format!("stem,s,weight,exponents,filtered,{},detected", names.join(","))
    }
}
