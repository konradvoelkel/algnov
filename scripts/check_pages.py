"""Dimensions of E_3, E_4, E_5, E_inf in each tridegree against the curated files (stem <= 110), "again" lines
dropped and h_1-towers ("loc") filled in, and the d_r with r >= 3 against the curated ones.
    python3 -I check_pages.py OUT.csv DIR_OF_6987227 STEM MAX_S"""

import csv, sys
from collections import Counter, defaultdict

out, d, S, SMAX = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
key = lambda r, f="Adams filtration": (int(r["stem"]), int(r[f]), int(r["weight"]))
rd = lambda x: Counter({int(a): int(b) for a, b in (y.split(":") for y in x.split())})
R = {key(r, "f"): (int(r["e2"]), rd(r["sources"]), rd(r["targets"])) for r in csv.DictReader(open(out))}
ok = lambda k: 0 < k[0] <= S and 2 * k[2] - k[0] <= SMAX
for page, r in (("E3", 3), ("E4", 4), ("E5", 5), ("Einfty", 99)):
    want, dr = Counter(), defaultdict(set)
    for row in csv.DictReader(open(f"{d}/algNovikov-{page}.csv")):
        k = key(row)
        i = row.get("drinfo") or ""
        if page != "Einfty" and i.isdigit() and (int(i) == r or r == 5):
            dr[k[0] - 1, k[1] + int(i), k[2], int(i)].add(row["drtarget"])
        if row["name"].endswith(" again"):
            continue
        n = S if row["h1target"] == "loc" else 0
        for j in range(n + 1):
            want[k[0] + j, k[1] + j, k[2] + j] += 1
    have = {
        k: e - sum(c for q, c in s.items() if q < r) - sum(c for q, c in t.items() if q < r)
        for k, (e, s, t) in R.items()
    }
    keys = [k for k in set(have) | set(want) if ok(k) and (have.get(k, 0) or want[k])]
    bad = sorted((k, have.get(k, 0), want[k]) for k in keys if have.get(k, 0) != want[k])
    print(page, f"{len(keys)} tridegrees, {len(bad)} differ", bad[:30])
    if dr:
        ours = Counter(
            {
                (*k, q): c
                for k, (e, s, t) in R.items()
                if ok((k[0] + 1, k[1], k[2]))
                for q, c in t.items()
                if (q == r or (r == 5 and q >= 5))
            }
        )
        theirs = Counter({k: len(v) for k, v in dr.items()})
        diff = sorted(
            (k, ours[k], theirs[k]) for k in set(ours) | set(theirs) if k[0] < S and ours[k] != theirs[k]
        )
        print(
            "   by target:",
            sum(theirs.values()),
            "curated differentials;",
            len(diff),
            "differences",
            diff[:20],
        )
