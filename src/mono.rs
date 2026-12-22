//! Monomials in variables of degrees 1, 3, 7, 15, 31, 63, 127 and polynomials in them mod 2^16 (or 2^32, 2^64).
//!
//! The same index sets serve the t_i, the l_i (coefficients of the logarithm) and the q_i = v_i/2,
//! since all three have degree 2^i - 1 (half the topological degree).
use std::collections::HashMap;

use crate::matrix::Int;

pub const VARS: usize = 7;
pub type Exp = [u8; VARS];

pub fn var_degree(i: usize) -> usize {
    (1 << (i + 1)) - 1
}

pub struct Monomials {
    pub max: usize,
    /// The monomials of each degree.
    pub list: Vec<Vec<Exp>>,
    index: HashMap<Exp, u32>,
    /// `times[i][m][a]`: the index of x_i * (monomial a of degree m), for m + deg x_i <= max.
    pub times: Vec<Vec<Vec<u32>>>,
    /// The degree of the monomial at each position without its power of x_1.
    pub rest_degree: Vec<usize>,
    /// Binomial coefficients modulo a power of 2.
    pub binomial: Vec<Vec<Int>>,
}

pub fn length(e: &Exp) -> usize {
    e.iter().map(|&x| x as usize).sum()
}

impl Monomials {
    pub fn new(max: usize) -> Self {
        assert!(max < 255);
        let mut list = vec![Vec::new(); max + 1];
        fn go(i: usize, d: usize, e: &mut Exp, max: usize, list: &mut Vec<Vec<Exp>>) {
            if i == VARS {
                list[d].push(*e);
                return;
            }
            let mut k = 0;
            while d + k * var_degree(i) <= max {
                e[i] = k as u8;
                go(i + 1, d + k * var_degree(i), e, max, list);
                k += 1;
            }
            e[i] = 0;
        }
        go(0, 0, &mut [0; VARS], max, &mut list);
        // Order by the exponents after the first one, those of lower degree first. The first exponent
        // is what is left, so multiplication by x_1 does not change the index.
        for l in &mut list {
            l.sort_by_key(|e| {
                let rest = (1..VARS).map(|i| e[i] as usize * var_degree(i)).sum::<usize>();
                (rest, *e)
            });
        }
        let mut index = HashMap::new();
        for l in &list {
            for (a, e) in l.iter().enumerate() {
                index.insert(*e, a as u32);
            }
        }
        let times = (0..VARS)
            .map(|i| {
                (0..=max)
                    .map(|m| {
                        if m + var_degree(i) > max {
                            return vec![];
                        }
                        let up = |e: &Exp| {
                            let mut e = *e;
                            e[i] += 1;
                            index[&e]
                        };
                        list[m].iter().map(up).collect()
                    })
                    .collect()
            })
            .collect();
        let mut binomial: Vec<Vec<Int>> = vec![vec![1]];
        for n in 1..=max {
            let old = &binomial[n - 1];
            let at = |k: usize| old.get(k).copied().unwrap_or(0);
            binomial.push((0..=n).map(|k| at(k).wrapping_add(if k > 0 { at(k - 1) } else { 0 })).collect());
        }
        let rest = |e: &Exp| (1..VARS).map(|i| e[i] as usize * var_degree(i)).sum();
        let rest_degree = list[max].iter().map(rest).collect();
        Self { max, list, index, times, rest_degree, binomial }
    }

    pub fn count(&self, m: usize) -> usize {
        self.list[m].len()
    }

    pub fn find(&self, e: &Exp) -> usize {
        self.index[e] as usize
    }
}

/// A square matrix per degree, row major: the row of a monomial in one set of variables is its
/// expansion in the other set.
pub struct BaseChange(pub Vec<Vec<Int>>);

type Poly = HashMap<Exp, Int>;

fn mul(a: &Poly, b: &Poly) -> Poly {
    let mut r = Poly::new();
    for (e, x) in a {
        for (f, y) in b {
            let g = std::array::from_fn(|i| e[i] + f[i]);
            let c = r.entry(g).or_insert(0);
            *c = c.wrapping_add(x.wrapping_mul(*y));
        }
    }
    r.retain(|_, c| *c != 0);
    r
}

fn power(a: &Poly, n: usize) -> Poly {
    let mut r = Poly::from([([0; VARS], 1)]);
    for _ in 0..n {
        r = mul(&r, a);
    }
    r
}

fn variable(i: usize) -> Poly {
    let mut e = [0; VARS];
    e[i] = 1;
    Poly::from([(e, 1)])
}

/// The Hazewinkel relation 2 l_n = sum_{0<=i<n} l_i v_{n-i}^{2^i}, with v = 2q:
/// l_n = q_n + sum_{0<i<n} 2^{2^i - 1} l_i q_{n-i}^{2^i}.
/// Returns (q in terms of l, l in terms of q).
pub fn hazewinkel(monos: &Monomials) -> (BaseChange, BaseChange) {
    let vars = (0..VARS).take_while(|&i| var_degree(i) <= monos.max).count();
    let (mut q_in_l, mut l_in_q): (Vec<Poly>, Vec<Poly>) = (vec![], vec![]);
    for n in 0..vars {
        let (mut q, mut l) = (variable(n), variable(n));
        // Here variable k stands for l_{k+1}, q_{k+1}.
        for i in 1..=n {
            let shift = (1usize << i) - 1;
            if shift >= Int::BITS as usize {
                continue;
            }
            let c = (1 as Int) << shift;
            let two = 1 << i;
            for (e, x) in mul(&variable(i - 1), &power(&q_in_l[n - i], two)) {
                let y = q.entry(e).or_insert(0);
                *y = y.wrapping_sub(c.wrapping_mul(x));
            }
            for (e, x) in mul(&l_in_q[i - 1], &power(&variable(n - i), two)) {
                let y = l.entry(e).or_insert(0);
                *y = y.wrapping_add(c.wrapping_mul(x));
            }
        }
        q_in_l.push(q);
        l_in_q.push(l);
    }
    (expand(monos, &q_in_l), expand(monos, &l_in_q))
}

fn expand(monos: &Monomials, images: &[Poly]) -> BaseChange {
    let mut out: Vec<Vec<Int>> = vec![vec![1]];
    for m in 1..=monos.max {
        let n = monos.count(m);
        let mut mat = vec![0 as Int; n * n];
        for (a, e) in monos.list[m].iter().enumerate() {
            let i = (0..VARS).find(|&i| e[i] > 0).unwrap();
            let mut f = *e;
            f[i] -= 1;
            let low = m - var_degree(i);
            let width = monos.count(low);
            let row = &out[low][monos.find(&f) * width..][..width];
            for (g, &x) in monos.list[low].iter().zip(row) {
                if x == 0 {
                    continue;
                }
                for (h, &y) in &images[i] {
                    let k = monos.find(&std::array::from_fn(|j| g[j] + h[j]));
                    let c = &mut mat[a * n + k];
                    *c = c.wrapping_add(x.wrapping_mul(y));
                }
            }
        }
        out.push(mat);
    }
    BaseChange(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base_changes_are_inverse_and_trivial_mod_2() {
        let monos = Monomials::new(32);
        let (a, b) = hazewinkel(&monos);
        for m in 0..=32 {
            let n = monos.count(m);
            for i in 0..n {
                for j in 0..n {
                    let s = (0..n).fold(0 as Int, |s, k| {
                        s.wrapping_add(a.0[m][i * n + k].wrapping_mul(b.0[m][k * n + j]))
                    });
                    assert_eq!(s, (i == j) as Int);
                    assert_eq!(a.0[m][i * n + j] & 1, (i == j) as Int);
                }
            }
        }
    }
}
