"""Test rule 0 of cmot_basis.py, the value of a class after h_1 is inverted.

usage: test_h1_local.py                                 small made-up cases
       test_h1_local.py OUT TABLE.txt FOLDER VALUES.csv     also the values of h1_local.py against products with h_1

The second test does not look at cocycles. For stem < 5 s - 10 the map from E_3 to its localization is an isomorphism (Andrews and
Miller, Corollary 4.4, applied to E_2 and d_2). So a class has the value 1 exactly if h_1^m times it, with m so large that the product
lies in this range, is not a target of a d_2."""

import csv
import sys
from collections import Counter, defaultdict

from check_cmot_basis import total
from cmot_basis import Span, comparison, in_generators, not_local, read_cmot, times, up
from h1_local import Local, local_term
from named import Table


def small():
    a, b, c = (frozenset({i}) for i in (1, 2, 3))
    value = {a: 1, b: 1, c: 0}
    local = lambda key, x: None if x - {1, 2, 3} else sum(value[frozenset({i})] for i in x) % 2  # noqa: E731
    span = lambda sums: {frozenset(x) for x in sums}  # noqa: E731
    # The sums with value 0 are spanned by a + b and c; no class with value 1 may simply be left out.
    assert span(not_local((), [a, b, c], local)) == {a | b, c}
    assert span(not_local((), [c, a | c], local)) == {c}
    assert span(not_local((), [a], local)) == set()
    assert span(not_local((), [c], local)) == {c}
    unknown = frozenset({4})
    assert not_local((), [a, unknown], local) == [a, unknown]

    class Few(Local):
        def __init__(self):
            self.names, self.one = type("T", (), {"towers": {"x": 0, "y": 0}}), {"x"}

    few = Few()
    assert (few({("x", 0)}), few({("x", 0), ("y", 0)}), few({("y", 0)}), few({("x", 1)})) == (1, 1, 0, 0)
    assert few({("z", 0)}) is None and few({("x", 0), ("z", 0)}) is None
    maps = {0: Span()}
    maps[0].add({("x", 0)}, {1})
    maps[0].add({("z", 0)}, {2})
    known = in_generators(maps, few)
    assert (known(0, frozenset({1})), known(0, frozenset({2})), known(0, frozenset({1, 2}))) == (1, None, None)
    assert [local_term(*k) for k in ((5, 3, 3), (6, 3, 4), (3, 1, 2))] == ["v1^2 [1-0]", None, None]


def products(out, table, folder, values):
    at, h = read_cmot(table)
    names = Table(folder, height=300)
    rows, hit = defaultdict(list), defaultdict(Span)
    for name in ("differentials", "permanent"):
        with open(f"{out}/{name}.csv") as f:
            for r in csv.DictReader(f):
                n, k, w, page = (int(r.get(x, 0)) for x in ("stem", "filtration", "weight", "page"))
                rows[n, k, w].append((page, total(r["source"] if page else r["class"])))
                if page == 2:
                    y = total(r["target"])
                    if hit[n - 1, k + 2, w][y] is None:
                        hit[n - 1, k + 2, w].add(y, ())
    last = max(rows)[0]
    local = in_generators(comparison(names, at, h, values, last), Local(folder, names))
    # Beyond this stem + filtration TABLE has no products.
    end = max(n + f for n, f, _ in at)
    count = Counter()
    for key, here in rows.items():
        s = 2 * key[2] - key[0]
        if s < 1:
            continue
        for page, x in here:
            if page == 2 or (value := local(key, x)) is None:
                count["left out"] += 1
                continue
            y, to = x, key
            while y and to[0] >= 5 * (2 * to[2] - to[0]) - 10 and to[0] + to[1] + 2 <= end:
                y, to = times(h, 1, to, y), up(to, 1)
            # d_2 into the last stem is not known.
            if y and (to[0] >= last or to[0] >= 5 * (2 * to[2] - to[0]) - 10):
                count["product out of range"] += 1
                continue
            assert value == bool(y and hit[to][y] is None), (key, x)
            count[f"value {value}"] += 1
    print(dict(count))


if __name__ == "__main__":
    small()
    if len(sys.argv) > 1:
        products(*sys.argv[1:])
