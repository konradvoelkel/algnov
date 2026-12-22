//! The algebraic Novikov spectral sequence of the complex BP_* (x) X_0 -> BP_* (x) X_1 -> ...
//!
//! In one degree t the complex is a sequence of integer matrices in the basis q^J x. The basis
//! element v^J x of BP_* (x) X is 2^{|J|} q^J x and has filtration |J| =: phi.
use std::collections::HashMap;

use rayon::prelude::*;

use crate::{
    lift::{Context, Table},
    matrix::add_multiple,
};

/// What is left of one degree t of C_{s-1} -> C_s after the cancellation of units.
#[derive(Default, Clone)]
pub struct Page {
    /// phi of the basis elements of C_{s-1} and of C_s, and the matrix.
    pub rows: Vec<usize>,
    pub columns: Vec<usize>,
    /// Which elements of C_s are not targets of a cancelled pair.
    pub free: Vec<bool>,
    pub matrix: Vec<u16>,
}

fn inverse(x: u16) -> u16 {
    (0..4).fold(x, |y, _| y.wrapping_mul(2u16.wrapping_sub(x.wrapping_mul(y))))
}

impl Context<'_> {
    /// The matrix of d_s in degree t in the basis q^J x on both sides, without the rows that are
    /// not in `keep`.
    fn matrix(&self, s: usize, t: usize, d: &Table, keep: &[bool]) -> (Vec<usize>, Vec<usize>, Vec<u16>) {
        let (generators, chains) = (&self.modi.generators, &self.modi.chains);
        let monos = self.monos;
        let columns = chains[s].lengths(monos, &generators[s], t);
        let all_rows = chains[s - 1].lengths(monos, &generators[s - 1], t);
        let width = columns.len();
        let rows: Vec<usize> = (0..all_rows.len()).filter(|&i| keep[i]).collect();
        let mut out = vec![0u16; rows.len() * width];
        let mask = ((1u32 << self.precision) - 1) as u16;
        if width > 0 {
            out.par_chunks_mut(width).zip(&rows).for_each(|(out, &i)| {
                let x = chains[s - 1].generator[i] as usize;
                let m = t - generators[s - 1][x].degree;
                let expansion = &self.q_in_l.0[m][chains[s - 1].rest[i] as usize * monos.count(m)..];
                let mut in_l = vec![0u16; width];
                for (&p, &c) in chains[s - 1].position[x].iter().zip(&expansion[..monos.count(m)]) {
                    if c != 0 {
                        add_multiple(&mut in_l, c, &d[t][p as usize * width..][..width]);
                    }
                }
                for (y, g) in generators[s].iter().enumerate().take_while(|(_, g)| g.degree <= t) {
                    let m = t - g.degree;
                    let n = monos.count(m);
                    let position = &chains[s].position[y][..n];
                    let mut in_q = vec![0u16; n];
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
                    *o &= mask;
                    let least = p.saturating_sub(all_rows[i]) as u32;
                    assert!(*o == 0 || o.trailing_zeros() >= least, "d does not preserve BP_* and I");
                }
            });
        }
        (rows.iter().map(|&i| all_rows[i]).collect(), columns, out)
    }

    /// Cancel all pairs with d(e) = unit f + ... and phi(e) = phi(f).
    pub fn page(&self, s: usize, t: usize, d: &Table, keep: &[bool]) -> Page {
        let (rows, columns, mut m) = self.matrix(s, t, d, keep);
        let (height, width) = (rows.len(), columns.len());
        let mask = ((1u32 << self.precision) - 1) as u16;
        let mut free = vec![true; width];
        let mut row_left = vec![true; height];
        // The columns of each phi are not contiguous.
        let mut by_phi: Vec<Vec<usize>> = vec![vec![]; t + 1];
        for (c, &p) in columns.iter().enumerate() {
            by_phi[p].push(c);
        }
        let mut pivot_row = vec![0u16; width];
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
            m.par_chunks_mut(width).with_min_len(1 + (1 << 18) / width).enumerate().for_each(|(i, row)| {
                if left[i] && row[f] != 0 {
                    let c = row[f].wrapping_mul(c);
                    for (o, &v) in row.iter_mut().zip(pivot) {
                        *o = o.wrapping_sub(c.wrapping_mul(v)) & mask;
                    }
                }
            });
        }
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
        }
    }

    /// All differentials d_r with r <= R out of the reduced C_{s-1}, by a Curtis reduction from
    /// the power `top` of I down. Returns pairs (k, r). For k >= t the pattern is periodic, so any
    /// top >= t + R gives the right answer for k <= t.
    pub fn differentials(&self, page: &Page, top: usize) -> Vec<(usize, usize)> {
        let width = page.columns.len();
        let mask = ((1u32 << self.precision) - 1) as u16;
        // By column and power of I: the source's k, and d of it divided by 2^k.
        let mut table: HashMap<(usize, usize), (usize, Vec<u16>)> = HashMap::new();
        let mut out = vec![];
        for k in (0..=top).rev() {
            for (i, _) in page.rows.iter().enumerate().filter(|(_, p)| **p <= k) {
                let mut y = page.matrix[i * width..][..width].to_vec();
                loop {
                    let lead = (0..width).filter(|&c| y[c] != 0).min_by_key(|&c| (y[c].trailing_zeros(), c));
                    let Some(c) = lead else { break };
                    let v = y[c].trailing_zeros();
                    let to = k + v as usize;
                    assert!(page.columns[c] <= to);
                    let Some((from, z)) = table.get(&(c, to)) else {
                        out.push((k, v as usize + 1));
                        table.insert((c, to), (k, y));
                        break;
                    };
                    let shift = (from - k) as u32;
                    // z[c] is a unit times 2^{v - shift}.
                    let unit = (y[c] >> v).wrapping_mul(inverse(z[c] >> (v - shift)));
                    for (o, &x) in y.iter_mut().zip(z) {
                        *o = o.wrapping_sub(unit.wrapping_mul(x) << shift) & mask;
                    }
                }
            }
        }
        out
    }
}
