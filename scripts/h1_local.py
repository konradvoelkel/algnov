"""The classes that stay non-zero when h_1 is inverted. No differential d_r with r >= 3 hits them: NOTE.md, section 8.

usage: h1_local.py FOLDER          checks the exponents of v_1 and the products with h_1; test_h1_local.py has more

For s >= 1 let c be the coefficient of the generator [s-0] = h_1^s in a cocycle of E_2, a polynomial in v_0, v_1, .... The
localization E_3 -> h_1^{-1} E_3 = F_2[h_1^{+-1}, v_1^2, v_2]/(v_2^2) (Andrews and Miller, Proposition 6.3) sends the class to
the sum of the terms v_1^{2i} v_2^e, e <= 1, of c. There is at most one such term in each degree."""

import csv
import re
import sys
from collections import Counter

from named import Table


def local_term(n, f, w):
    """The monomial v_1^{2i} v_2^e h_1^s of this degree in the localized E_3 as the name of a term, None if there is none."""
    s, m = 2 * w - n, 2 * (n - w)  # m = n - s = 4 i + 6 e
    e = m // 2 % 2
    i, k = (m - 6 * e) // 4, f - s
    if s < 1 or i < 0 or k != 2 * i + e:
        return None
    return "".join([f"v1^{2 * i} "] * (i > 0) + ["v2 "] * e) + f"[{s}-0]"


def read_cocycles(path):
    with open(path) as f:
        return {r["name"]: r["cocycle"].split(" + ") for r in csv.DictReader(f)}


class Local:
    """The value of a sum of named classes (name, power of v_0) in the localized E_3: 0 or 1, None if a name is not in the table."""

    def __init__(self, folder, names):
        self.names, self.one = names, set()
        for name, terms in read_cocycles(f"{folder}/towers.csv").items():
            n, f, w = names.towers[name][:3]
            if 2 * w - n >= 1 and local_term(n, f, w) in terms:
                self.one.add(name)

    def __call__(self, x):
        if any(name not in self.names.towers for name, _ in x):
            return None
        return sum(a == 0 and name in self.one for name, a in x) % 2


def check(folder):
    names = Table(folder)
    local, count = Local(folder, names), Counter()
    # The coefficient of h_1^s in a cocycle is a cycle for v_1 -> v_0: no odd power of v_1.
    for name, terms in read_cocycles(f"{folder}/towers.csv").items():
        n, f, w = names.towers[name][:3]
        s = 2 * w - n
        if s < 1:
            continue
        here = [t for t in terms if t.endswith(f"[{s}-0]")]
        count["cocycles with a term on h_1^s"] += bool(here)
        for t in here:
            v1 = re.search(r"v1(?:\^(\d+))? ", t)
            assert not v1 or int(v1[1] or 1) % 2 == 0, (name, t)
        product = names.times(1, (name, 0))
        if product is not None:
            assert local(product) == local({(name, 0)}), (name, "times h_1")
            count["products with h_1"] += 1
            count["of these not 0"] += local(product)
    count["towers that stay"] = len(local.one)
    print(dict(count))


if __name__ == "__main__":
    check(sys.argv[1])
