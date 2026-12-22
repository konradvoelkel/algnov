//! Matrix products modulo 2^16, or 2^32 or 2^64 with the features `bits32` and `bits64`.
use rayon::prelude::*;

#[cfg(not(any(feature = "bits32", feature = "bits64")))]
pub type Int = u16;
#[cfg(all(feature = "bits32", not(feature = "bits64")))]
pub type Int = u32;
#[cfg(feature = "bits64")]
pub type Int = u64;

pub fn mask(bits: u32) -> Int {
    ((1 as Int) << bits) - 1
}

/// The product is computed in tiles of `TILE` rows and `PANEL` columns, which fit into the vector
/// registers. `DEPTH` rows of a panel of the right factor fit into the first level cache, and
/// `ROWS` rows of the left factor into the second.
const TILE: usize = 6;
const PANEL: usize = 64 / size_of::<Int>();
const DEPTH: usize = 256;
const ROWS: usize = 72;

/// a b, for b with `middle` rows and `width` columns.
pub fn multiply(a: &[Int], b: &[Int], middle: usize, width: usize) -> Vec<Int> {
    if middle == 0 || width == 0 {
        return vec![0; a.len().checked_div(middle).unwrap_or(0) * width];
    }
    let mut out = vec![0 as Int; a.len() / middle * width];
    let used: Vec<bool> = b.par_chunks_exact(width).map(|row| row.iter().any(|&v| v != 0)).collect();
    let used: Vec<usize> = (0..middle).filter(|&h| used[h]).collect();
    let mut packed = vec![[0 as Int; PANEL]; width.div_ceil(PANEL) * DEPTH];
    for depth in used.chunks(DEPTH) {
        // The rows `depth` of b, panel by panel; a panel beyond the last column is filled with 0.
        packed.par_chunks_mut(DEPTH).with_min_len(16).enumerate().for_each(|(p, panel)| {
            let columns = p * PANEL..((p + 1) * PANEL).min(width);
            for (to, &h) in panel.iter_mut().zip(depth) {
                to[..columns.len()].copy_from_slice(&b[h * width..][columns.clone()]);
                to[columns.len()..].fill(0);
            }
        });
        out.par_chunks_mut(ROWS * width).zip(a.par_chunks(ROWS * middle)).for_each(|(out, a)| {
            // For each tile the columns of a that are not 0 there, with their places in `depth`.
            let mut factors = [[(0, [0 as Int; TILE]); DEPTH]; ROWS.div_ceil(TILE)];
            let mut counts = [0; ROWS.div_ceil(TILE)];
            for ((factors, count), a) in factors.iter_mut().zip(&mut counts).zip(a.chunks(TILE * middle)) {
                for (place, &h) in depth.iter().enumerate() {
                    let mut x = [0 as Int; TILE];
                    for (x, a) in x.iter_mut().zip(a.chunks_exact(middle)) {
                        *x = a[h];
                    }
                    if x != [0; TILE] {
                        factors[*count] = (place, x);
                        *count += 1;
                    }
                }
            }
            for (p, panel) in packed.as_chunks::<DEPTH>().0.iter().enumerate() {
                let columns = p * PANEL..((p + 1) * PANEL).min(width);
                for ((out, factors), &count) in out.chunks_mut(TILE * width).zip(&factors).zip(&counts) {
                    let sum = tile(&factors[..count], panel);
                    for (out, sum) in out.chunks_exact_mut(width).zip(&sum) {
                        for (o, &v) in out[columns.clone()].iter_mut().zip(sum) {
                            *o = o.wrapping_add(v);
                        }
                    }
                }
            }
        });
    }
    out
}

/// The product of `TILE` rows and one panel: `a` has the numbers of the rows of b and the factors.
#[cfg(not(all(target_feature = "avx2", not(any(feature = "bits32", feature = "bits64")))))]
fn tile(a: &[(usize, [Int; TILE])], b: &[[Int; PANEL]; DEPTH]) -> [[Int; PANEL]; TILE] {
    let mut sum = [[0 as Int; PANEL]; TILE];
    for (h, x) in a {
        let row = &b[*h];
        for (sum, &x) in sum.iter_mut().zip(x) {
            for (o, &v) in sum.iter_mut().zip(row) {
                *o = o.wrapping_add(x.wrapping_mul(v));
            }
        }
    }
    sum
}

/// The same with all sums in registers, which the compiler does not find reliably.
#[cfg(all(target_feature = "avx2", not(any(feature = "bits32", feature = "bits64"))))]
fn tile(a: &[(usize, [Int; TILE])], b: &[[Int; PANEL]; DEPTH]) -> [[Int; PANEL]; TILE] {
    use std::arch::x86_64::*;
    const { assert!(PANEL == 32) };
    let mut out = [[0 as Int; PANEL]; TILE];
    // SAFETY: avx2 is there at compile time, and every pointer is to 16 numbers of an array of 32.
    unsafe {
        let mut sum = [[_mm256_setzero_si256(); 2]; TILE];
        for (h, x) in a {
            let row = &b[*h];
            let low = _mm256_loadu_si256(row.as_ptr().cast());
            let high = _mm256_loadu_si256(row.as_ptr().add(16).cast());
            for (sum, &x) in sum.iter_mut().zip(x) {
                let x = _mm256_set1_epi16(x as i16);
                sum[0] = _mm256_add_epi16(sum[0], _mm256_mullo_epi16(x, low));
                sum[1] = _mm256_add_epi16(sum[1], _mm256_mullo_epi16(x, high));
            }
        }
        for (out, sum) in out.iter_mut().zip(sum) {
            _mm256_storeu_si256(out.as_mut_ptr().cast(), sum[0]);
            _mm256_storeu_si256(out.as_mut_ptr().add(16).cast(), sum[1]);
        }
    }
    out
}

/// How many rows [`add_all`] adds at once.
pub const UNROLL: usize = 8;

/// out += the sum of the x[i] b[i], where b[i] may be longer than `out`
pub fn add_all(out: &mut [Int], x: &[Int; UNROLL], b: &[&[Int]; UNROLL]) {
    let n = out.len();
    let b: [&[Int]; UNROLL] = std::array::from_fn(|i| &b[i][..n]);
    for j in 0..n {
        let mut v = out[j];
        for i in 0..UNROLL {
            v = v.wrapping_add(x[i].wrapping_mul(b[i][j]));
        }
        out[j] = v;
    }
}

/// out += x row
pub fn add_multiple(out: &mut [Int], x: Int, row: &[Int]) {
    for (o, &v) in out.iter_mut().zip(row) {
        *o = o.wrapping_add(x.wrapping_mul(v));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn product_agrees_with_the_definition() {
        let mut x = 1u64;
        let mut next = |zeros: u64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            if (x >> 40) % 8 < zeros { 0 } else { (x >> 20) as Int }
        };
        let sizes = [1, 3, 4, 33, 47, 48, 97, 160, 161, 330];
        for (n, &middle) in sizes.iter().enumerate() {
            for (m, &width) in sizes.iter().enumerate() {
                let height = sizes[(n + 3 * m) % sizes.len()];
                let mut a: Vec<Int> = (0..height * middle).map(|_| next(m as u64 % 8)).collect();
                let mut b: Vec<Int> = (0..middle * width).map(|_| next(n as u64 % 8)).collect();
                a[..middle].fill(0);
                b[middle / 2 * width..][..width].fill(0);
                let have = multiply(&a, &b, middle, width);
                for i in 0..height {
                    for j in 0..width {
                        let term = |k: usize| a[i * middle + k].wrapping_mul(b[k * width + j]);
                        let want = (0..middle).fold(0 as Int, |s, k| s.wrapping_add(term(k)));
                        assert_eq!(have[i * width + j], want, "{height} {middle} {width}");
                    }
                }
            }
        }
    }
}
