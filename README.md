# algnov

A program for the **algebraic Novikov spectral sequence at the prime 2, with all its differentials**. By a theorem of Gheorghe, Wang and Xu it is
the C-motivic Adams spectral sequence of the cofibre of τ. The method is Guozhen Wang's, who also wrote the program behind the published tables.
This program does one step of it, the lift to BP_\*BP, in another way.

The table through stem 180 is in [`data/`](data/README.md); it takes about 3 hours and 46 GB on a desktop with 8 cores. Through stem 150 it takes 21 minutes
and 11 GB, through stem 120 2.5 minutes and 2.6 GB.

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
| 180 | 40 | 15 | 3 h | 46 GB |

(A desktop with 8 cores and AVX2, 14 to 16 threads.)

### Names, products, and differentials between named classes

```bash
mkdir names && target/release/algnov 120 40 14 table.csv - names
```

A sixth argument names a folder for three files (`-` stands for no state file, which cannot be used together with names):

| File | Content |
|---|---|
| `resolution.csv` | the generators `[s-i]` of the minimal resolution over P and their differentials; `1.0.2.0.0.0.0[1-3]` is t₁t₃² times `[1-3]` |
| `towers.csv` | E₂ as a sum of h₀-towers: name, degree and length of each tower, its products with h₁, h₂, …, and a cocycle. An empty product is out of range, `0` is zero. |
| `differentials.csv` | each d_r with source and target as sums of classes; r = 0 marks elements on which all d_r vanish |

A class is written `v0^a v1^b … [s-i]`: the last term of its cocycle, in the style of the machine table of Isaksen, Wang and Xu. **Such a name is an
address in this resolution, not an invariant**; section 6 of [`NOTE.md`](NOTE.md) says what is canonical. `scripts/match_names.py` finds the
names of the published charts among these classes, as far as h₀, h₁, h₂ and the differentials determine them.

To stem 120 the names and products take 7 seconds, and the three files have 15 MB; to stem 150 they take 24 seconds. Naming the differentials needs the whole run,
with a little more memory (3.2 GB instead of 2.6 GB to stem 120).

Checked to stem 120 with s ≤ 40 by `scripts/check_names.sh`, 2026-12-22:

- The classes are as many as in `data/algnov-120.csv` in all 15,262 degrees, and there the sources of the differentials and the permanent cycles span E₂.
- h_i h_j = h_j h_i, and d₂(h_i x) = h_i d₂(x) + h₀h_{i-1}²x (the last term for i ≥ 4) in all 89,981 cases with h_i x ≠ 0 in range.
- **Ext over ℂ:** the ranks of h₀ to h₆ agree in all 16,528 cases where the long exact sequence of τ determines a nonzero rank, and lie within its bounds in all others.
- **Machine table of Isaksen, Wang and Xu:** 3,836 of 5,573 classes have the same name. All 833 differentials that start at a class of the same name in both have the same length
  and a target of the same name.
- **Their curated table, to stem 110:** the ranks of h₀, h₁ and h₂ agree in 8,919 comparisons and differ in 3, at (90,9,48), (104,16,54) and (104,17,56). Of 5,041 names, 3,809 belong to
  exactly one class here; for the other 1,232 several classes fit, mostly in degrees with classes on h₁-towers that their table does not list. 16 of 17,250 conditions do not fit;
  they are not explained one by one.

### The groups

```bash
cargo build --release --features bits64 && target/release/algnov groups 60 24 52 groups.csv
```

writes the groups Ext over BP_\*BP themselves, that is the homotopy groups of the cofibre of τ, with the multiplications by 2, η, ν and σ, hidden extensions included
([`NOTE.md`](NOTE.md), section 10). The run checks that its precision determines the groups and stops if not. This one takes about 12 seconds.
A line has the exponents e of the cyclic groups Z/2^e, elements that span the filtration (`f:coordinates`), and the images of the generators; `?` is out of range.
The last column, `detected`, has the leading forms of those elements in the names of the table of differentials (`0` if the form is zero on E₂).
`scripts/groups_basis.py` translates it to the basis of `cmot`, with the same inputs as `scripts/cmot_basis.py`.

Checked by `scripts/check_groups.py` in the stems 1 to 60 with s ≤ 24, 2026-12-23: the filtration quotients agree with the table of the spectral sequence in all 800 degrees. Against the published E∞ page of
Isaksen, Wang and Xu with its hidden extensions: 564 of 565 groups have the same type, and all compared images of η and ν have the same order.
To stem 80 with s ≤ 16 the result is the same: 568 of 569 groups, and all compared images (35 seconds). The other group is in stem 45, s = 3: Z/16 and three Z/2, because 4θ₄.₅ is not zero there. The authors describe this hidden 4-extension in arXiv:2001.04511; their table has no column for it.

**The method and the result are not new in this range**: Isaksen, Wang and Xu computed the multiplications by 2, η and ν in the same way.

### Time and memory

`python3 scripts/measure.py target/release/algnov OUT` runs the stems 50, 60, …, 150 one after the other and writes time, peak memory and the load by other programs to `OUT/runs.csv`.

### The maps from and to Ext over ℂ

```bash
python3 scripts/sphere_map.py names motivic-c-large.csv.gz 120
```

writes `bottom-cell.csv`, the map Ext over ℂ → E₂, and `top-cell.csv`, the map E₂ → Ext over ℂ onto the classes that τ kills, as far as the products
with h₀, h₁, …, exactness and d₂ determine them. A class of the sphere is written `stem.filtration.index` as in the atlas's table; on the top cell x stands for τ^{m-1}x, where τ^m x = 0.
Classes with the same products cannot be told apart in this way. To settle them the program compares its resolution with the one that `cmot` (sseq fork) computed over the motivic
Steenrod algebra, by a chain map:

```bash
algnov chain-map res.bin 160 values.csv          # res.bin: the resolution stored by cmot; 160: stem + filtration
python3 scripts/exact_map.py names table.txt motivic-c-large.csv.gz values.csv
python3 scripts/sphere_map.py names motivic-c-large.csv.gz 120 40 exact
```

With a file of lines `stem,filtration,weight` as last argument, `chain-map` compares only these degrees and computes only the generators that they depend on. Where few degrees are missing this is
much faster: the 54 degrees in the stems 109 to 115 with stem + filtration from 160 to 176 that the products leave open take 46 seconds and 2.2 GB (10,680 of 69,109 generators).

The second command writes the exact images `bottom-exact.csv` and `top-exact.csv`, the third carries them along the products to `bottom-cell-full.csv` and `top-cell-full.csv`.
The file `res.bin` is too large to publish (16 GB to stem + filtration 232); `cmot` computes it again. `table.txt` is its text output.

Results with stem + filtration ≤ 160 (23 minutes on 16 threads, 3.7 GB; with ≤ 140 three minutes, 1.2 GB):

- The comparison is an isomorphism in all 18,224 degrees.
- All 18,205 images that the products alone had determined agree with the exact ones. In all 21,628 classes with several possible images listed, the exact one is among them.
- Carried on to stem 120 there is no contradiction, and **through stem 112 every class has one image in both maps**. In the stems 113 to 120 it is open for 92 of 20,986 classes
  (all stems) from the bottom cell and 159 of 38,941 to the top cell, all on h₁-towers and beyond stem + filtration 160.
- Against the published names (`scripts/check_sphere_map.py ... -full`): 1,951 agree, 19 differ by what those names leave open, 5 differ. The five go back to three rows of the
  published E₂ table of the cofibre (`algNovikov-E2.csv`) that **we do not understand**. The tables may follow a convention that we missed, or this program or our matching of names may be wrong:
  - *D M P h₂² + D² h₀ m* (83,16,44) is listed with h₀-multiple M P h₀ r and without d₂. The authors' table for the sphere has h₀ times it equal to a multiple of τ, and
    d₂ = D² h₀² e₀²; this program finds the latter.
  - *h₂ · _D² c₀ e₀²* (91,18,48) is listed as D² d₀ l. This program finds the further term _t M h₀² d₀ e₀², as the authors' table for the sphere suggests. It decides what D² d₀ l and
    D² h₀ d₀ l are here.
  - *g C₀* (82,12,45) is listed with h₁ g C₀ = 0 and h₂ g C₀ = D h₁² j₁, also in the table for the sphere. We find no class with both, here and in the table of Ext over ℂ by
    `cmot`: if h₁ g C₀ = 0, then h₂ g C₀ has the further term (D e₁ + C₀) h₂ g. Only our own programs speak against the tables here. It decides what D j₁ and D h₁ j₁ are here.
- With the exact maps `scripts/match_names.py` (last two arguments) finds exactly one class for 4,214 of the 5,041 published names, instead of 3,809 by products and d₂ alone.

### The differentials in the basis of `cmot`

The names here are addresses in this program's resolution. For work with the products and maps that `cmot` computes, the differentials can be written in its generators instead:

```bash
algnov 120 40 14 table.csv - names
python3 scripts/cmot_basis.py names table.txt values.csv out 112 40 14   # differentials.csv, permanent.csv, degrees.csv
python3 scripts/check_cmot_basis.py out table.txt data/algnov-150.csv
python3 scripts/test_permanent.py out table.txt names values.csv
python3 scripts/test_h1_local.py out table.txt names values.csv
python3 scripts/cmot_maps.py table.txt maps.csv 112 224                  # both maps, from the output of cmot alone
python3 scripts/check_cmot_tables.py out maps.csv TABLES                 # TABLES: what cmot_tables of the sseq fork writes
```

The cofibres of 2, η and ν modulo τ, with the maps from the bottom and to the top cell (NOTE.md, section 9). The first command needs one Adams–Novikov filtration more than the second,
and `sphere` is what `cmot_basis.py` wrote for the same stems:

```sh
algnov 60 41 14 table.csv - names cofibres
python3 scripts/cofibre_tables.py names table.txt values.csv sphere cofibres 60 40 14   # writes cofibres/C2, cofibres/Ceta, cofibres/Cnu
python3 scripts/check_cofibre_tables.py cofibres table.txt sphere
```

A class is (stem, filtration, weight, index) with the index of the generator in `table.txt`; a sum is written `i+j`, zero as `-`, and `?` is something that is not known, as in the tables of `cmot_tables`. The files say up to
what each source and target is determined, and `degrees.csv` lists every degree with E₂ ≠ 0, also those outside the range. The first lines of the script describe the columns.

Results through stem 112 (seconds, from the files of the runs above):

- The ranks are those of `data/algnov-150.csv` in every degree with s ≤ 40, and d₂ obeys the Leibniz rule with the products by h₀ to h₆ of `cmot`.
- The rows for s ≥ 40 are h₁ times those before, h₁ being an isomorphism there. Test: from s = 33 on in the same way, the computed ranks up to s = 40 come out.
- For 21,353 of 21,490 classes with d_r = 0 for r ≤ 14 the script proves d_r = 0 for all r, by degrees, products and h₁-division. Test: with the differentials longer than d₂, d₃, … hidden, the
  rules never prove it for a class that has one.
- 15 degrees from stem 109 on have a `?`; `degrees.csv` lists them as `partial`. With the images in these degrees from the chain map (see above) there is none left through stem 115; the 18,146 differentials known
  before stay the same, and 31 are new.
- The maps from and to the sphere agree with the 46,294 images found by the chain map, and to stem + filtration 100 with `cmot_tables`. There d₂(xy) = d₂(x) y also holds for its
  products by c₀, d₀ and the other factors y with d₂(y) = 0.

Sections 7 and 8 of [`NOTE.md`](NOTE.md) have the method.

## How it was checked

With s ≤ 40, by the scripts in `scripts/`. **For the differentials in the stems 121 to 180 we know no published table to compare with; there only E₂,
the h₁-towers and the 1-line were checked.**

- E₂ equals coker τ ⊕ ker τ on Ext over the C-motivic Steenrod algebra (computed by the independent program in the sseq fork): through stem 180 in
  all 42195 tridegrees that this table reaches (stem + Adams filtration ≤ 266).
- All 2436 differentials of the machine table in [IWX-data] are found, with the same lengths, d₂ to d₉. That table ends at stem 120 and weight 61; it omits
  the d₂ between h₁-towers.
- E₃, E₄, E₅ and E_∞ against the curated tables in [IWX-data] through stem 110: at most 11 of more than 3000 tridegrees differ on
  each page, all in stems 103 to 110. Most are differentials marked as uncertain in the curated files;
  three contradict the authors' own E₂ or machine table; two, at the edge in stem 110, are d₂ that the curated files do not list.
- The h₁-towers that survive are those of Andrews and Miller, and Ext¹ has the known orders (weight ≤ 90).
- Through stem 120 the table is the same as the one computed by the first version of the program.

The program asserts at run time that d∘d = 0 modulo I^R, that all coefficients lie in BP_\*, and that d respects the powers of I.

To repeat the comparison, unpack [IWX-data], take
[`motivic-c-large.csv.gz`](https://github.com/konradvoelkel/spheres/blob/main/data/ext/motivic-c-large.csv.gz) from the atlas, and run

```bash
scripts/check.sh data/algnov-180.csv PATH/TO/6987227 PATH/TO/motivic-c-large.csv.gz 180 40 15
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
