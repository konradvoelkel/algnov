//! The algebraic Novikov spectral sequence of the complex BP_* (x) X_0 -> BP_* (x) X_1 -> ...
//!
//! In one degree t the complex is a sequence of integer matrices in the basis q^J x. The basis
//! element v^J x of BP_* (x) X is 2^{|J|} q^J x and has filtration |J| =: phi.
use std::collections::HashMap;

use rayon::prelude::*;

use crate::{
    lift::{Context, Table},
    matrix::{Int, add_multiple, mask},
    modi::xor,
};

/// What is left of one degree t of C_{s-1} -> C_s after the cancellation of units.
#[derive(Default, Clone)]
pub struct Page {
    /// phi of the basis elements of C_{s-1} and of C_s, and the matrix.
    pub rows: Vec<usize>,
    pub columns: Vec<usize>,
    /// Which elements of C_s are not targets of a cancelled pair.
    pub free: Vec<bool>,
    pub matrix: Vec<Int>,
    /// The basis elements of C_s behind the columns.
    pub kept: Vec<usize>,
    /// If wanted: for each row the leading part of its source, as bits for the basis of C_{s-1}.
    pub sources: Option<Vec<Vec<u64>>>,
}

/// The power of I of a source, d of it divided by 2^k, and its leading part if wanted.
type Reduced = (usize, Vec<Int>, Option<Vec<u64>>);

/// A differential d_r from the power k of I. If the ends are wanted, the elements on which all d_r vanish
/// are listed too, with r = 0 and no target.
pub struct Differential {
    pub k: usize,
    pub r: usize,
    /// If wanted: the basis elements in the leading parts of the source and the target.
    pub ends: Option<(Vec<usize>, Vec<usize>)>,
}

fn ones(v: &[u64]) -> Vec<usize> {
    (0..v.len() * 64).filter(|i| v[i / 64] >> (i % 64) & 1 == 1).collect()
}

fn inverse(x: Int) -> Int {
    (0..6).fold(x, |y, _| y.wrapping_mul((2 as Int).wrapping_sub(x.wrapping_mul(y))))
}

/// The position of the first entry that has the given bit.
fn first_with(row: &[Int], bit: Int) -> usize {
    const STEP: usize = 64;
    let has = |part: &&[Int]| part.iter().fold(0, |all, &x| all | x) & bit != 0;
    let step = row.chunks(STEP).position(|part| has(&part)).unwrap();
    step * STEP + row[step * STEP..].iter().position(|&x| x & bit != 0).unwrap()
}

impl Context<'_> {
    /// The matrix of d_s in degree t in the basis q^J x on both sides, without the rows that are
    /// not in `keep`.
    pub fn matrix(&self, s: usize, t: usize, d: &Table, keep: &[bool]) -> (Vec<usize>, Vec<usize>, Vec<Int>) {
        let (generators, chains) = (&self.modi.generators, &self.modi.chains);
        let monos = self.monos;
        let columns = chains[s].lengths(monos, &generators[s], t);
        let all_rows = chains[s - 1].lengths(monos, &generators[s - 1], t);
        let width = columns.len();
        let rows: Vec<usize> = (0..all_rows.len()).filter(|&i| keep[i]).collect();
        let mut out = vec![0 as Int; rows.len() * width];
        let bits = mask(self.precision);
        if width > 0 {
            out.par_chunks_mut(width).zip(&rows).for_each(|(out, &i)| {
                let x = chains[s - 1].generator[i] as usize;
                let m = t - generators[s - 1][x].degree;
                let expansion = &self.q_in_l.0[m][chains[s - 1].rest[i] as usize * monos.count(m)..];
                let mut in_l = vec![0 as Int; width];
                for (&p, &c) in chains[s - 1].position[x].iter().zip(&expansion[..monos.count(m)]) {
                    if c != 0 {
                        add_multiple(&mut in_l, c, &d[t][p as usize * width..][..width]);
                    }
                }
                for (y, g) in generators[s].iter().enumerate().take_while(|(_, g)| g.degree <= t) {
                    let m = t - g.degree;
                    let n = monos.count(m);
                    let position = &chains[s].position[y][..n];
                    let mut in_q = vec![0 as Int; n];
                    for (&p, row) in position.iter().zip(self.l_in_q.0[m].chunks_exact(n)) {
                        if in_l[p as usize] != 0 {
                            add_multiple(&mut in_q, in_l[p as usize], row);
                        }
                    }
                    for (&p, v) in position.iter().zip(in_q) {
                        out[p as usize] = v;
                    }
                }
                for (o, &p) in out.iter_mut().zip(&columns) {
                    *o &= bits;
                    let least = p.saturating_sub(all_rows[i]) as u32;
                    assert!(*o == 0 || o.trailing_zeros() >= least, "d does not preserve BP_* and I");
                }
            });
        }
        (rows.iter().map(|&i| all_rows[i]).collect(), columns, out)
    }

    /// Cancel all pairs with d(e) = unit f + ... and phi(e) = phi(f).
    pub fn page(&self, s: usize, t: usize, d: &Table, keep: &[bool], track: bool) -> Page {
        self.cancel(self.matrix(s, t, d, keep), keep, track)
    }

    /// The same for the cofibre of eta (a = 1) or nu (a = 2): the complex V + q_1^a V with
    /// d(x + q_1^a y) = dx + [d, q_1^a] y + q_1^a dy, in degree t the sum of V_t and V_{t-a}. See NOTE.md, section 9.
    pub fn cone_page(&self, s: usize, t: usize, a: usize, d: &Table, keep: &[bool]) -> Page {
        self.cancel(self.cone(s, t, a, d, keep), keep, true)
    }

    fn cone(
        &self,
        s: usize,
        t: usize,
        a: usize,
        d: &Table,
        keep: &[bool],
    ) -> (Vec<usize>, Vec<usize>, Vec<Int>) {
        let all = |t: usize| vec![true; self.modi.chains[s - 1].count[t]];
        let low = self.matrix(s, t, d, &all(t));
        if t < a {
            return low;
        }
        let ((phi, columns, low), (top_phi, top_columns, high)) =
            (low, self.matrix(s, t - a, d, &all(t - a)));
        let (h, w, w1) = (phi.len(), columns.len(), top_columns.len());
        let width = w + w1;
        let bits = mask(self.precision);
        let mut m = vec![];
        for i in (0..keep.len()).filter(|&i| keep[i]) {
            let start = m.len();
            m.resize(start + width, 0 as Int);
            let row = &mut m[start..];
            let Some(i) = i.checked_sub(h) else {
                row[..w].copy_from_slice(&low[i * w..][..w]);
                continue;
            };
            // Multiplication by q_1 does not change the number of a chain.
            let own = &high[i * w1..][..w1];
            row[w..].copy_from_slice(own);
            row[..w].copy_from_slice(&low[i * w..][..w]);
            for (o, &x) in row.iter_mut().zip(own) {
                *o = o.wrapping_sub(x) & bits;
            }
            for (&o, &p) in row.iter().zip(&columns) {
                let least = p.saturating_sub(top_phi[i]) as u32;
                assert!(
                    o == 0 || o.trailing_zeros() >= least,
                    "the attaching map does not preserve BP_* and I"
                );
            }
        }
        let phi = [phi, top_phi].concat();
        ((0..phi.len()).filter(|&i| keep[i]).map(|i| phi[i]).collect(), [columns, top_columns].concat(), m)
    }

    /// All differentials with r <= R for the cofibre of 2, that is of V/2, where v^J x has filtration |J|. The leading
    /// parts of the sources and targets are lists of chains.
    pub fn mod_two(&self, s: usize, t: usize, d: &Table) -> Vec<Differential> {
        let (rows, columns, m) = self.matrix(s, t, d, &vec![true; self.modi.chains[s - 1].count[t]]);
        let (width, r_max) = (columns.len(), self.precision as usize);
        let mut order: Vec<usize> = (0..width).collect();
        order.sort_by_key(|&j| (columns[j], j));
        // In the opposite order, so that the leading term of a target is a source of nothing.
        let mut from: Vec<usize> = (0..rows.len()).collect();
        from.sort_by_key(|&i| std::cmp::Reverse((rows[i], i)));
        let mut table: HashMap<usize, (usize, Vec<u64>, Vec<u64>)> = HashMap::new();
        let mut out = vec![];
        for i in from {
            let k = rows[i];
            let mut y = vec![0u64; width.div_ceil(64)];
            for (b, &j) in order.iter().enumerate() {
                let q = columns[j];
                // The coefficient of v^K; it is known for |K| < |J| + R.
                if (k..k + r_max).contains(&q) && m[i * width + j] >> (q - k) & 1 == 1 {
                    y[b / 64] |= 1 << (b % 64);
                }
            }
            let mut source = vec![0u64; rows.len().div_ceil(64)];
            source[i / 64] = 1 << (i % 64);
            loop {
                let first = y.iter().position(|&x| x != 0).map(|w| w * 64 + y[w].trailing_zeros() as usize);
                let Some(b) = first.filter(|&b| columns[order[b]] < k + r_max) else {
                    out.push(Differential { k, r: 0, ends: Some((ones(&source), vec![])) });
                    break;
                };
                if let Some((from, z, z_source)) = table.get(&b) {
                    xor(&mut y, z);
                    if *from == k {
                        xor(&mut source, z_source);
                    }
                    continue;
                }
                let q = columns[order[b]];
                let target = ones(&y).into_iter().map(|b| order[b]).filter(|&j| columns[j] == q).collect();
                out.push(Differential { k, r: q - k + 1, ends: Some((ones(&source), target)) });
                table.insert(b, (k, y, source));
                break;
            }
        }
        out
    }

    fn cancel(&self, matrix: (Vec<usize>, Vec<usize>, Vec<Int>), keep: &[bool], track: bool) -> Page {
        let (rows, columns, mut m) = matrix;
        let mut tracks: Option<Vec<Vec<u64>>> = track.then(|| {
            let unit = |i: usize| {
                let mut v = vec![0; keep.len().div_ceil(64)];
                v[i / 64] = 1 << (i % 64);
                v
            };
            (0..keep.len()).filter(|&i| keep[i]).map(unit).collect()
        });
        let (height, width) = (rows.len(), columns.len());
        let bits = mask(self.precision);
        let mut free = vec![true; width];
        let mut row_left = vec![true; height];
        // The columns of each phi are not contiguous.
        let mut by_phi: Vec<Vec<usize>> =
            vec![vec![]; rows.iter().chain(&columns).max().map_or(0, |p| p + 1)];
        for (c, &p) in columns.iter().enumerate() {
            by_phi[p].push(c);
        }
        let mut pivot_row = vec![0 as Int; width];
        for e in 0..height {
            let row = &m[e * width..][..width];
            let Some(&f) = by_phi[rows[e]].iter().find(|&&c| free[c] && row[c] & 1 == 1) else {
                continue;
            };
            pivot_row.copy_from_slice(row);
            let c = inverse(row[f]);
            free[f] = false;
            row_left[e] = false;
            let (pivot, left) = (&pivot_row, &row_left);
            // An even multiple of the pivot has a higher power of I than the rest of the source.
            if let Some(tracks) = &mut tracks {
                let own = tracks[e].clone();
                for i in (0..height).filter(|&i| left[i] && m[i * width + f] & 1 == 1) {
                    xor(&mut tracks[i], &own);
                }
            }
            m.par_chunks_mut(width).with_min_len(1 + (1 << 18) / width).enumerate().for_each(|(i, row)| {
                if left[i] && row[f] != 0 {
                    let c = row[f].wrapping_mul(c);
                    for (o, &v) in row.iter_mut().zip(pivot) {
                        *o = o.wrapping_sub(c.wrapping_mul(v)) & bits;
                    }
                }
            });
        }
        let sources =
            tracks.map(|tracks| (0..height).filter(|&i| row_left[i]).map(|i| tracks[i].clone()).collect());
        let kept: Vec<usize> = (0..width).filter(|&c| free[c]).collect();
        let matrix = (0..height)
            .filter(|&i| row_left[i])
            .flat_map(|i| kept.iter().map(move |&c| (i, c)))
            .map(|(i, c)| m[i * width + c])
            .collect();
        Page {
            rows: (0..height).filter(|&i| row_left[i]).map(|i| rows[i]).collect(),
            columns: kept.iter().map(|&c| columns[c]).collect(),
            free,
            matrix,
            kept,
            sources,
        }
    }

    /// All differentials d_r with r <= R out of the reduced C_{s-1}, by a Curtis reduction from
    /// the power `top` of I down. For k >= t the pattern is periodic, so any
    /// top >= t + R gives the right answer for k <= t.
    pub fn differentials(&self, page: &Page, top: usize) -> Vec<Differential> {
        let width = page.columns.len();
        let bits = mask(self.precision);
        // By column and power of I: the source's k, d of it divided by 2^k, and its leading part.
        let mut table: HashMap<(usize, usize), Reduced> = HashMap::new();
        let mut out = vec![];
        for k in (0..=top).rev() {
            for (i, _) in page.rows.iter().enumerate().filter(|(_, p)| **p <= k) {
                let mut y = page.matrix[i * width..][..width].to_vec();
                let mut source = page.sources.as_ref().map(|sources| sources[i].clone());
                loop {
                    // The first of the entries with the least valuation.
                    let all = y.iter().fold(0, |all, &x| all | x);
                    if all == 0 {
                        let ends = source.as_ref().map(|source| (ones(source), vec![]));
                        out.extend(ends.map(|ends| Differential { k, r: 0, ends: Some(ends) }));
                        break;
                    }
                    let v = all.trailing_zeros();
                    let c = first_with(&y, all.isolate_lowest_one());
                    let to = k + v as usize;
                    assert!(page.columns[c] <= to);
                    let Some((from, z, z_source)) = table.get(&(c, to)) else {
                        let target =
                            || (0..width).filter(|&c| y[c] >> v & 1 == 1).map(|c| page.kept[c]).collect();
                        let ends = source.as_ref().map(|source| (ones(source), target()));
                        out.push(Differential { k, r: v as usize + 1, ends });
                        table.insert((c, to), (k, y, source));
                        break;
                    };
                    let shift = (from - k) as u32;
                    if let (0, Some(source), Some(z)) = (shift, &mut source, z_source) {
                        xor(source, z);
                    }
                    // z[c] is a unit times 2^{v - shift}.
                    let unit = (y[c] >> v).wrapping_mul(inverse(z[c] >> (v - shift)));
                    for (o, &x) in y.iter_mut().zip(z) {
                        *o = o.wrapping_sub(unit.wrapping_mul(x) << shift) & bits;
                    }
                }
            }
        }
        out
    }
}
