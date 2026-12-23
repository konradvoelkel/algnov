"""The groups of `algnov groups` with the classes that detect their elements in the basis of `cmot`.

usage: groups_basis.py GROUPS.csv FOLDER TABLE.txt VALUES.csv OUT.csv

FOLDER, TABLE.txt and VALUES.csv as for cmot_basis.py. In the column `detected` each entry becomes the list of the leading forms of
x, v0 x, v0^2 x, ... as sums of generators of cmot (`i+j`, zero as `-`), separated by `|`, as long as they are not zero; `?` is not known."""

import csv
import sys

from cmot_basis import comparison, read_cmot, text
from named import Table, total


def main():
    path, folder, table, values, out = sys.argv[1:]
    rows = list(csv.DictReader(open(path)))
    last = max(int(r["stem"]) for r in rows)
    names = Table(folder)
    at, h = read_cmot(table)
    maps = comparison(names, at, h, values, last)
    unknown = 0
    for r in rows:
        n, w = int(r["stem"]), int(r["weight"])
        entries = []
        for place, form in zip(r["filtered"].split(";"), r["detected"].split(";"), strict=True):
            f = int(place.split(":")[0])
            x, forms = total(form), []
            assert all(m in names.towers for m, _ in x), form
            while True:
                x = {(m, a) for m, a in x if a < names.towers[m][3]}
                if not x:
                    break
                y = maps[n, f + len(forms), w][x] if (n, f + len(forms), w) in maps else None
                unknown += y is None
                forms.append(text(y))
                x = {(m, a + 1) for m, a in x}
            entries.append("|".join(forms) or "-")
        r["detected"] = ";".join(entries)
    with open(out, "w") as f:
        writer = csv.DictWriter(f, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} groups, {unknown} leading forms not translated")


if __name__ == "__main__":
    main()
