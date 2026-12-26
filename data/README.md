# Tables

| File | Stems | s | R | Checked |
|---|---|---|---|---|
| `algnov-120.csv` | ≤ 120 | ≤ 40 | 14 | all of `scripts/check.sh`, 2026-12-22 |
| `algnov-150.csv` | ≤ 150 | ≤ 40 | 14 | the same, 2026-12-22; we know no published table with the differentials in the stems 121 to 150 |
| `algnov-180.csv` | ≤ 180 | ≤ 40 | 15 | the same, 2026-12-26; here too no published table beyond stem 120 |
| `motivic-resolution-40.bin` | stem + filtration ≤ 40 | | | for the test of the chain map only |

The tables agree on the stems they share. The last file is the start of the minimal resolution over the C-motivic Steenrod algebra as `cmot`
(<https://github.com/konradvoelkel/sseq>) stores it; the rest of this page is about the tables.

Each line is a tridegree with nonzero E_2, except that powers k > max(weight, 40) of I are left out (only the h_0-tower of stem 0 goes on).

| Column | |
|---|---|
| `stem`, `f`, `weight` | the tridegree in the C-motivic Adams spectral sequence of the cofibre of τ; `f` is the Adams filtration |
| `s`, `k` | Adams-Novikov filtration and power of I: `s = 2 weight - stem`, `f = s + k` |
| `e2` | dimension of E_2 |
| `sources` | `r:n ...`: n differentials d_r leave, r ≥ 2 |
| `targets` | `r:n ...`: n differentials d_r arrive |

Only ranks are given; for names of classes and products run the program with a folder for names (README, "Use"). Differentials with r > R are not computed. Through stem 80 with s ≤ 30 a run with
R = 45 found no others, and by degree there are none; beyond, d_r with r > R are not excluded.

Licence: CC BY 4.0, <https://creativecommons.org/licenses/by/4.0/>. The published tables used for the comparison are not in this repository.
