"""Test the rules by which cmot_basis.py proves that all differentials vanish on a class: test_permanent.py OUT TABLE.txt [FOLDER VALUES.csv]

For each P the differentials longer than d_P are hidden: their sources count as classes with d_r = 0 for r <= P only. Whatever the rules
prove from the rest must be a sum of classes that no differential at all leaves, as OUT has them. With FOLDER and VALUES.csv, the arguments of cmot_basis.py,
rule 0 (h1_local.py) is tested too."""

import sys
from collections import defaultdict

from check_cmot_basis import total
from cmot_basis import Span, comparison, in_generators, permanent, read_cmot
from h1_local import Local
from named import Table


def main():
    import csv

    out, table, *more = sys.argv[1:]
    at, h = read_cmot(table)
    rows = defaultdict(list)
    for name in ("differentials", "permanent"):
        with open(f"{out}/{name}.csv") as f:
            for r in csv.DictReader(f):
                key = int(r["stem"]), int(r["filtration"]), int(r["weight"])
                page = int(r.get("page", 0))
                x = total(r["source"] if page else r["class"])
                rows[key].append((page, x, total(r["target"]) if page else None))
    last, local = max(rows)[0], None
    if more:
        names = Table(more[0], height=300)
        local = in_generators(comparison(names, at, h, more[1], last), Local(more[0], names))
    for hide in range(2, 10):
        seen, targets = {}, defaultdict(list)
        for (n, f, w), here in rows.items():
            seen[n, f, w] = [(page if page <= hide else 0, x, y) for page, x, y in here]
            for page, _, y in here:
                if 0 < page <= hide:
                    targets[n - 1, f + page, w].append((page, y))
        proved = permanent(seen, targets, at, h, last, hide, (), local)
        hidden = sum(page > hide for here in rows.values() for page, _, _ in here)
        good = wrong = 0
        for key, span in list(proved.items()):
            true = Span()
            for page, x, _ in rows[key]:
                if page == 0 and x is not None:
                    true.add(x, ())
            unknown = any(x is None for _, x, _ in rows[key])
            for x, _ in span.rows.values():
                if true[x] is not None:
                    good += 1
                elif not unknown:
                    wrong += 1
        print(f"P = {hide}: {hidden} differentials hidden, {good} classes proved, {wrong} WRONG")


if __name__ == "__main__":
    main()
