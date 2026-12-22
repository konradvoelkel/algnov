# algnov

A program for the **algebraic Novikov spectral sequence at the prime 2, with all its differentials**. By a theorem of Gheorghe, Wang and Xu it is
the C-motivic Adams spectral sequence of the cofibre of τ. The method is Guozhen Wang's, who also wrote the program behind the published tables.
This program does one step of it, the lift to BP_\*BP, in another way.

The table through stem 150 is in [`data/`](data/README.md); it takes about 21 minutes and 11 GB on a desktop with 8 cores. Through stem 120 it takes
2.5 minutes and 2.6 GB.

## Where the ideas come from

Almost everything here is other people's mathematics.

**The method is Guozhen Wang's.** His observation is that the algebraic Novikov filtration is defined on any cofree resolution of BP_\*BP-comodules, not
only on the cobar complex. So one can take a minimal one: resolve over P = BP_\*BP/I, the dual Steenrod algebra with degrees doubled; lift the
resolution to BP_\*BP; filter the primitives by powers of I = (2, v₁, v₂, …); read off E₂ and all differentials with the Curtis algorithm. This is
his paper [Wang] and his program [MinimalResolution](https://github.com/pouiyter/MinimalResolution) (2020). The tables published by Isaksen, Wang
and Xu [IWX-data], on which their computation of the stable stems to dimension 90 rests [IWX], were computed in this way. If you use this program,
please cite [Wang].

**What the result means** is the theorem of Bogdan Gheorghe, Guozhen Wang and Zhouli Xu [GWX]: the algebraic Novikov spectral sequence is the
C-motivic Adams spectral sequence of the cofibre of τ. The spectral sequence itself is due to Novikov [Novikov] and Miller [Miller].

**Other ingredients**

| Idea | From |
|---|---|
| Differentials of a filtered complex from a table of leading terms | Curtis; Curtis, Goerss, Mahowald and Milgram [CGMM]; in this form Wang and Xu [WX] |
| Lift the differentials arbitrarily, then remove the error in d∘d by successive corrections along a filtration, each found by solving over the resolution of the associated graded algebra | Christian Nassau [Nassau, section 7], for the C-motivic Steenrod algebra and the Bockstein filtration, starting from the same algebra P. The C-motivic program in [our fork](https://github.com/konradvoelkel/sseq) of [SpectralSequences/sseq](https://github.com/SpectralSequences/sseq) does this, and it suggested trying the same over BP_\*BP |
| The logarithm of the formal group law, Hazewinkel's generators, the right unit in these terms | standard, see [Ravenel, Appendix A2] |
| Cancelling pairs of basis elements before the spectral sequence is computed | standard (Gaussian elimination, algebraic Morse theory) |
| h₁-localisation, used as a check | Michael Andrews and Haynes Miller [AM] |

**What is done differently here.** With q_i = v_i/2, the ring L = Z₍₂₎[q₁, q₂, …] is also the polynomial ring on the coefficients of the logarithm,
and I^k = BP_\* ∩ 2^k L. Over L the Hopf algebroid becomes trivial. So "modulo I^R" is integer arithmetic modulo 2^R, d∘d is a matrix product, and no
coproduct of BP_\*BP is ever expanded. Wang lifts by Gaussian elimination over BP_\*; here Nassau's
corrections run along the powers of I. Each step splits into one small problem over P for each monomial in 2, v₁, v₂, ….
[`NOTE.md`](NOTE.md) has the statements and proofs. The parts are elementary, and we have not searched the literature for them: we do not claim
that they are new. If you know them from somewhere, please tell us, and we will cite it.

**Code.** All code was written for this repository. Wang's program was read to understand the algorithm; no code was copied from it, nor from sseq.

**Who wrote it.** The program, the note and this text were written by Claude (Anthropic) for Konrad Völkel, who set the task and is responsible for
the repository. It grew out of the [Atlas of Spheres](https://spheres.konradvoelkel.com). No expert has reviewed it; what supports the results are
the proofs in the note and the comparisons below.

## Use

Needs a current stable Rust (tested with 1.98 and 1.100).

```bash
cargo build --release
```

```bash
./target/release/algnov 50 20 10 out.csv
```

The arguments are the largest stem, the largest Adams-Novikov filtration s, and the precision R: all d_r with r ≤ R are computed, longer ones are not
seen. R is at most 15; for 31 or 63 build with `--features bits32` or `--features bits64`. The columns are described in [`data/README.md`](data/README.md).
A fifth argument names a file in which the state of the run is saved about once a minute. If the file exists, the run is continued from it.
The build uses the instruction set of the machine it runs on (`.cargo/config.toml`).

| Stem | s ≤ | R | Time | Memory |
|---|---|---|---|---|
| 50 | 20 | 8 | under 1 s | 17 MB |
| 80 | 30 | 10 | 4 s | 0.17 GB |
| 120 | 40 | 14 | 2.5 min | 2.6 GB |
| 150 | 40 | 14 | 21 min | 11 GB |

(A desktop with 8 cores and AVX2, 14 to 16 threads.)

## How it was checked

With s ≤ 40, by the scripts in `scripts/`. **For the differentials in the stems 121 to 150 we know no published table to compare with; there only E₂,
the h₁-towers and the 1-line were checked.**

- E₂ equals coker τ ⊕ ker τ on Ext over the C-motivic Steenrod algebra (computed by the independent program in the sseq fork): through stem 150 in
  all 26874 tridegrees that this table reaches (stem + Adams filtration ≤ 230).
- All 2436 differentials of the machine table in [IWX-data] are found, with the same lengths, d₂ to d₉. That table ends at stem 120 and weight 61; it omits
  the d₂ between h₁-towers.
- E₃, E₄, E₅ and E_∞ against the curated tables in [IWX-data] through stem 110: at most 11 of more than 3000 tridegrees differ on
  each page, all in stems 103 to 110. Most are differentials marked as uncertain in the curated files;
  three contradict the authors' own E₂ or machine table; two, at the edge in stem 110, are d₂ that the curated files do not list.
- The h₁-towers that survive are those of Andrews and Miller, and Ext¹ has the known orders (weight ≤ 75).
- Through stem 120 the table is the same as the one computed by the first version of the program.

The program asserts at run time that d∘d = 0 modulo I^R, that all coefficients lie in BP_\*, and that d respects the powers of I.

To repeat the comparison, unpack [IWX-data], take
[`motivic-c-large.csv.gz`](https://github.com/konradvoelkel/spheres/blob/main/data/ext/motivic-c-large.csv.gz) from the atlas, and run

```bash
scripts/check.sh data/algnov-150.csv PATH/TO/6987227 PATH/TO/motivic-c-large.csv.gz 150 40 14
```

## References

- [AM] M. Andrews, H. Miller, *Inverting the Hopf map*, [arXiv:1710.08018](https://arxiv.org/abs/1710.08018).
- [CGMM] E. B. Curtis, P. Goerss, M. Mahowald, R. J. Milgram, *Calculations of unstable Adams E₂ terms for spheres*, Lecture Notes in Math. 1286, Springer, 1987, 208–266.
- [GWX] B. Gheorghe, G. Wang, Z. Xu, *The special fiber of the motivic deformation of the stable homotopy category is algebraic*, Acta Math. 226 (2021), 319–407, [arXiv:1809.09290](https://arxiv.org/abs/1809.09290).
- [IWX] D. C. Isaksen, G. Wang, Z. Xu, *Stable homotopy groups of spheres: From dimension 0 to 90*, [arXiv:2001.04511](https://arxiv.org/abs/2001.04511).
- [IWX-data] D. C. Isaksen, G. Wang, Z. Xu, *Classical algebraic Novikov charts and C-motivic Adams charts for the cofiber of τ*, 2022, [doi:10.5281/zenodo.6987227](https://doi.org/10.5281/zenodo.6987227).
- [Miller] H. R. Miller, *Some algebraic aspects of the Adams-Novikov spectral sequence*, thesis, Princeton University, 1975.
- [Nassau] C. Nassau, *Computing a minimal resolution over the Steenrod algebra*, [arXiv:1910.04063](https://arxiv.org/abs/1910.04063).
- [Novikov] S. P. Novikov, *Methods of algebraic topology from the point of view of cobordism theory*, Izv. Akad. Nauk SSSR Ser. Mat. 31 (1967), 855–951.
- [Ravenel] D. C. Ravenel, *Complex cobordism and stable homotopy groups of spheres*, Academic Press, 1986.
- [Wang] G. Wang, *Computations of the Adams-Novikov E₂-term*, Chinese Ann. Math. Ser. B 42 (2021), 551–560, [doi:10.1007/s11401-021-0277-2](https://doi.org/10.1007/s11401-021-0277-2).
- [WX] G. Wang, Z. Xu, *The algebraic Atiyah-Hirzebruch spectral sequence of real projective spectra*, [arXiv:1601.02185](https://arxiv.org/abs/1601.02185).

## Licence

Code and texts: Apache License 2.0 ([`LICENSE`](LICENSE)). Tables in `data/`: CC BY 4.0.
