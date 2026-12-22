"""Read what `algnov ... NAMES` writes. A class is (name of a tower, a) for v0^a times the tower."""

import csv
import re
from collections import defaultdict

csv.field_size_limit(10**9)
H = [f"h{i}" for i in range(1, 9)]


def split(term):
    """'v0^2 v1 [3-1]' -> ('v1 [3-1]', 2)"""
    m = re.fullmatch(r"v0(?:\^(\d+))? (.*)", term)
    return (m[2], int(m[1] or 1)) if m else (term, 0)


def total(text):
    return frozenset() if text == "0" else frozenset(split(x) for x in text.split(" + "))


class Table:
    def __init__(self, folder, height=140):
        self.towers, self.at = {}, defaultdict(list)
        with open(f"{folder}/towers.csv") as f:
            for r in csv.DictReader(f):
                n, f_, w, s, k = (int(r[x]) for x in ("stem", "f", "weight", "s", "k"))
                length = int(r["length"]) if r["length"] else 10**6
                h = {i: total(r[x]) for i, x in enumerate(H, 1) if r.get(x)}
                self.towers[r["name"]] = (n, f_, w, length, h)
                for a in range(min(length, height)):
                    self.at[n, f_ + a, w].append((r["name"], a))

    def times(self, i, x):
        """h_i x as a set of classes, None if out of range."""
        name, a = x
        n, f, w, length, h = self.towers[name]
        if i == 0:
            return frozenset({(name, a + 1)} if a + 1 < length else ())
        if i not in h:
            return None
        if any(m not in self.towers for m, _ in h[i]):
            return None  # beyond the stems of the table
        return frozenset((m, b + a) for m, b in h[i] if b + a < self.towers[m][3])


def rank(rows):
    """The rank over F_2 of sets."""
    basis = {}
    for row in rows:
        row = set(row)
        while row:
            p = max(row)
            if p not in basis:
                basis[p] = row
                break
            row = row ^ basis[p]
    return len(basis)


def curated(folder, page, last=110):
    """The rows of algNovikov-<page>.csv by name. A row "X again" has further terms of the values for X."""
    with open(f"{folder}/algNovikov-{page}.csv") as f:
        rows = [r for r in csv.DictReader(f) if int(r["stem"]) <= last]
    out = {}
    for r in sorted(rows, key=lambda r: r["name"].endswith(" again")):
        name = r["name"].removesuffix(" again")
        if name not in out:
            out[name] = r
            continue
        old = out[name]
        for x in ("h0target", "h1target", "h2target", "drtarget"):
            if r.get(x) and r[x] != old[x]:
                old[x] = " + ".join(y for y in (old[x], r[x]) if y)
        if r.get("drinfo") and not old["drinfo"]:
            old["drinfo"] = r["drinfo"]
    return out
