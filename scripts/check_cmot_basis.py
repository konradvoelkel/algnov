"""Check what cmot_basis.py wrote: check_cmot_basis.py OUT TABLE.txt ALGNOV.csv 

1. The numbers of sources and targets of each d_r in each degree are those of ALGNOV.csv, the output of a run without names.
2. d_2 is a derivation for the products by the h_i that `cmot` computed: d_2(h_i x) = h_i d_2(x) + d_2(h_i) x, where
   d_2(h_i) = h_0 h_{i-1}^2 for i >= 4 and 0 for i <= 3.
3. d_r is linear over h_0, ..., h_3 for r >= 3, up to the targets of shorter differentials."""

import csv
import sys
from collections import Counter, defaultdict

from cmot_basis import read_cmot, weight_of


def total(text):
    """None for something that is not known."""
    if text == "?":
        return None
    return frozenset() if text == "-" else frozenset(map(int, text.split("+")))


def sums(text):
    return [total(x) for x in text.split("|")] if text != "-" else []


def solve(rows, x):
    """The indices of the rows with sum x (sets), None if there are none. The rows must be independent."""
    basis = {}
    for j, row in enumerate(rows):
        row, tag = set(row), {j}
        while row and (p := max(row)) in basis:
            row, tag = row ^ basis[p][0], tag ^ basis[p][1]
        assert row, "dependent"
        basis[max(row)] = row, tag
    x, tag = set(x), set()
    while x:
        if (p := max(x)) not in basis:
            return None
        x, tag = x ^ basis[p][0], tag ^ basis[p][1]
    return tag


def main():
    out, table, algnov = sys.argv[1:4]
    at, h = read_cmot(table)
    state, rows, targets = {}, defaultdict(list), defaultdict(lambda: defaultdict(list))
    with open(f"{out}/degrees.csv") as f:
        for r in csv.DictReader(f):
            key = tuple(int(r[x]) for x in ("stem", "filtration", "weight"))
            state[key] = r["differentials"]
            assert len(at[key]) == int(r["dimension"])
    last = max(n for n, _, _ in state)
    assert set(state) == {k for k in at if k[0] <= last}, "a degree is missing"
    count = Counter()
    for name in ("differentials", "permanent"):
        with open(f"{out}/{name}.csv") as f:
            for r in csv.DictReader(f):
                n, f_, w = key = tuple(int(r[x]) for x in ("stem", "filtration", "weight"))
                page = int(r.get("page", 0))
                x = r["source"] if page else r["class"]
                y = r["target"] if page else "-"
                rows[key].append((page, total(x), total(y)))
                if page:
                    targets[n - 1, f_ + page, w][page].append(total(y))

    # 1. Ranks.
    want = {}
    with open(algnov) as f:
        for r in csv.DictReader(f):
            key = int(r["stem"]), int(r["f"]), int(r["weight"])
            ranks = [Counter({int(a): int(b) for a, b in (z.split(":") for z in r[c].split())}) for c in ("sources", "targets")]
            want[key] = int(r["e2"]), *ranks
    limit = max(2 * w - n for n, _, w in want)
    for key in state:
        if key not in want:
            assert key[0] == 0 or 2 * key[2] - key[0] > limit, key
            continue
        e2, sources, hit = want.pop(key)
        assert e2 == len(at[key]) == len(rows[key]), key
        assert sources == Counter(page for page, _, _ in rows[key] if page), key
        count["1. degrees with the same dimension and sources"] += 1
        if key[0] < last:
            assert hit == Counter({page: len(v) for page, v in targets[key].items()}), key
            count["1. degrees with the same targets"] += 1
    left = [k for k in want if k[0] <= last]
    assert not left, left[:3]

    # 2. and 3.
    def times(i, key, x):
        out = set()
        for j in x:
            out ^= h.get((i, key[1], key[0] + key[1], j), set())
        return out

    def up(key, i):
        return key[0] + 2**i - 1, key[1] + 1, key[2] + weight_of(i)

    def d2(key, x):
        """None if not known."""
        if not x:
            return set()
        here = rows.get(key)
        if state.get(key) not in ("complete", "h1"):
            return None
        value = set()
        for j in solve([r[1] for r in here], x):
            if here[j][0] == 2:
                value ^= here[j][2]
        return value

    for key, here in rows.items():
        for page, x, y in here:
            if x is None or page and y is None:
                continue
            n, f_, w = key
            for i in range(7):
                hx, up_key = times(i, key, x), up(key, i)
                if up_key[0] > last:
                    continue
                have = d2(up_key, hx)
                if have is None:
                    count["2. cases outside the table"] += 1
                    continue
                want_ = times(i, (n - 1, f_ + 2, w), y) if page == 2 else set()
                if i >= 4:
                    a = up(key, i - 1)
                    b = up(a, i - 1)
                    want_ ^= times(0, b, times(i - 1, a, times(i - 1, key, x)))
                assert have == want_, (key, i, sorted(x), have, want_)
                count["2. cases of the Leibniz rule for d_2"] += 1
                count["2. of these not 0 = 0"] += bool(have)
                if page < 3 or i > 3:
                    continue
                parts = [rows[up_key][j] for j in solve([r[1] for r in rows[up_key]], hx)] if hx else []
                assert all(q == 0 or q >= page for q, _, _ in parts), key
                goal = times(i, (n - 1, f_ + page, w), y)
                for q, _, z in parts:
                    if q == page:
                        goal ^= z
                shorter = [z for q, v in targets[up_key[0] - 1, up_key[1] + page, up_key[2]].items() if q < page for z in v]
                if None in shorter:
                    count["3. cases outside the table"] += 1
                    continue
                assert solve(shorter, goal) is not None, (key, i, page)
                count["3. cases of linearity of d_r, r >= 3"] += 1
                count["3. of these with h_i d_r(x) not 0"] += bool(times(i, (n - 1, f_ + page, w), y))
    for line in sorted(count):
        print(f"{line}: {count[line]}")


if __name__ == "__main__":
    main()
