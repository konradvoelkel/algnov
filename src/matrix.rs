//! Matrix products modulo 2^16.
use rayon::prelude::*;

/// Blocks of the right factor that fit into the second level cache.
const WIDTH: usize = 1024;
const HEIGHT: usize = 128;
/// Rows per task.
const ROWS: usize = 16;
const UNROLL: usize = 8;

/// a b, for b with `middle` rows and `width` columns.
pub fn multiply(a: &[u16], b: &[u16], middle: usize, width: usize) -> Vec<u16> {
    if middle == 0 || width == 0 {
        return vec![0; if middle == 0 { 0 } else { a.len() / middle * width }];
    }
    let chunks = width.div_ceil(WIDTH);
    let mut used = vec![false; middle * chunks];
    used.par_chunks_mut(chunks).zip(b.par_chunks(width)).for_each(|(used, row)| {
        for (used, part) in used.iter_mut().zip(row.chunks(WIDTH)) {
            *used = part.iter().any(|&v| v != 0);
        }
    });
    let mut out = vec![0u16; a.len() / middle * width];
    out.par_chunks_mut(ROWS * width).zip(a.par_chunks(ROWS * middle)).for_each(|(out, a)| {
        for chunk in 0..chunks {
            let columns = chunk * WIDTH..((chunk + 1) * WIDTH).min(width);
            for first in (0..middle).step_by(HEIGHT) {
                let rows = first..(first + HEIGHT).min(middle);
                for (out, a) in out.chunks_exact_mut(width).zip(a.chunks_exact(middle)) {
                    let out = &mut out[columns.clone()];
                    let mut factors = [0u16; UNROLL];
                    let mut parts: [&[u16]; UNROLL] = [&[]; UNROLL];
                    let mut n = 0;
                    for h in rows.clone().filter(|&h| a[h] != 0 && used[h * chunks + chunk]) {
                        factors[n] = a[h];
                        parts[n] = &b[h * width..][columns.clone()];
                        n += 1;
                        if n == UNROLL {
                            add_all(out, &factors, &parts);
                            n = 0;
                        }
                    }
                    for (&x, part) in factors[..n].iter().zip(&parts[..n]) {
                        add_multiple(out, x, part);
                    }
                }
            }
        }
    });
    out
}

fn add_all(out: &mut [u16], x: &[u16; UNROLL], b: &[&[u16]; UNROLL]) {
    let n = out.len();
    let b: [&[u16]; UNROLL] = std::array::from_fn(|i| &b[i][..n]);
    for j in 0..n {
        let mut v = out[j];
        for i in 0..UNROLL {
            v = v.wrapping_add(x[i].wrapping_mul(b[i][j]));
        }
        out[j] = v;
    }
}

/// out += x row
pub fn add_multiple(out: &mut [u16], x: u16, row: &[u16]) {
    for (o, &v) in out.iter_mut().zip(row) {
        *o = o.wrapping_add(x.wrapping_mul(v));
    }
}
