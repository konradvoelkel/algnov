"""Compare the output of cmot_basis.py and cmot_maps.py with the tables that `cmot_tables` writes.

usage: check_cmot_tables.py OUT MAPS.csv TABLES

1. The classes of the cofibre have the same degrees and indices.
2. The maps i and p are the same.
3. d_2(xy) = d_2(x) y for every factor y of the products of the cofibre with d_2(y) = 0. (The other factors are left out.)"""

import csv
import gzip
import json
import re
import sys
from collections import Counter

from check_cmot_basis import solve, total


def main():
    out, maps, tables = sys.argv[1:]
    with open(f"{tables}/manifest.json") as f:
        bound = json.load(f)["max_degree"]
    count = Counter()

    def rows(path):
        with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as f:
            for r in csv.DictReader(f):
                yield tuple(int(r[x]) for x in ("stem", "filtration", "weight")), r

    state = {key: r["differentials"] for key, r in rows(f"{out}/degrees.csv")}
    dimension = {key: int(r["dimension"]) for key, r in rows(f"{out}/degrees.csv")}
    last = max(n for n, _, _ in state)
    in_range = lambda key: key[0] <= last and key[0] + key[1] <= bound  # noqa: E731

    classes = Counter(key for key, _ in rows(f"{tables}/cofiber.csv.gz") if in_range(key))
    assert classes == {k: d for k, d in dimension.items() if in_range(k)}
    count["1. degrees with the same classes"] = len(classes)

    torsion = {
        (*key[:2], int(r["index"])): int(r["tau_torsion"])
        for key, r in rows(f"{tables}/sphere.csv.gz")
        if r["tau_torsion"] not in ("free", "")
    }
    theirs = {}
    for name in "ip":
        for key, r in rows(f"{tables}/map-{name}.csv.gz"):
            theirs[name, *key, int(r["index"])] = r["image"]
    for key, r in rows(maps):
        if (have := theirs.get((r["map"], *key, int(r["index"])))) is None:
            continue
        if "?" in (r["image"], have):
            count[f"2. {r['map']}: not known here"] += 1
            continue
        if r["map"] == "p" and have != "-":
            # x of torsion order m stands for tau^(m-1) x in the files of sphere_map.py.
            terms = [re.fullmatch(r"(?:tau\^(\d+)\*)?(\d+)", x) for x in have.split("+")]
            for x in terms:
                assert int(x[1] or 0) == torsion[key[0] - 1, key[1] + 1, int(x[2])] - 1, (key, have)
            have = "+".join(x[2] for x in terms)
        assert total(have) == total(r["image"]), (r["map"], key, r["index"], have, r["image"])
        count[f"2. {r['map']}: the same image"] += 1
        count[f"2. {r['map']}: of these not 0"] += have != "-"

    basis = {key: [] for key in state}
    for key, r in rows(f"{out}/differentials.csv"):
        basis[key].append((int(r["page"]), r["source"], r["target"]))
    for key, r in rows(f"{out}/permanent.csv"):
        basis[key].append((0, r["class"], "-"))

    def d2(key, x):
        if not x:
            return frozenset()
        if state.get(key) not in ("complete", "h1"):
            return None
        value = frozenset()
        for j in solve([total(s) for _, s, _ in basis[key]], x):
            page, _, target = basis[key][j]
            if page == 2:
                value ^= total(target)
        return value

    factors = {}
    for key, r in rows(f"{tables}/factors.csv"):
        if r["ring"] == "C":
            factors[r["factor"]] = key, total(r["class"])
    cycles = [y for y, (key, c) in factors.items() if d2(key, c) == frozenset()]
    product = {(key, int(r["index"])): r for key, r in rows(f"{tables}/products-cofiber.csv.gz")}

    def times(key, x, y):
        value = frozenset()
        for k in x:
            if (key, k) not in product or product[key, k][y] == "?":
                return None
            value ^= total(product[key, k][y])
        return value

    for (key, k), _ in product.items():
        x = frozenset({k})
        if (dx := d2(key, x)) is None:
            continue
        for y in cycles:
            (n, f_, w), _ = factors[y]
            to = key[0] + n, key[1] + f_, key[2] + w
            xy, dxy = times(key, x, y), times((key[0] - 1, key[1] + 2, key[2]), dx, y)
            if xy is None or dxy is None or (have := d2(to, xy)) is None:
                count["3. cases outside the tables"] += 1
                continue
            assert have == dxy, (key, k, y, have, dxy)
            count["3. cases of d_2(xy) = d_2(x) y"] += 1
            count["3. of these not 0 = 0"] += bool(have)
            count["3. of these not 0 = 0, y not an h_i"] += bool(have) and not (y[0] == "h" and y[1:].isdigit())
    print(f"stem + filtration <= {bound}, {len(cycles)} of {len(factors)} factors")
    for line in sorted(count):
        print(f"{line}: {count[line]}")


if __name__ == "__main__":
    main()
