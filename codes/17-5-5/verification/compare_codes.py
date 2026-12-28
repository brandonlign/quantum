"""Compute Table 9 of the revised paper.

Compares the [[17,5,5]] code in generators.txt with the [[18,5,5]] and
[[18,6,5]] codes in Grassl's table, whose stabilizer matrices are in table9/.
Standard library only; run without -O.
"""
import re
import sys
from collections import Counter
from math import comb
from pathlib import Path

if sys.flags.optimize:
    raise RuntimeError("Run without -O: this check uses assertions")

HERE = Path(__file__).resolve().parent


def matrix(name):
    rows = re.findall(r"\[([01 ]+)\|([01 ]+)\]", (HERE / "table9" / name).read_text())
    return [tuple(sum(int(b) << i for i, b in enumerate(half.split())) for half in row) for row in rows]


def paulis(path):
    return [(sum((c in "XY") << i for i, c in enumerate(w)), sum((c in "ZY") << i for i, c in enumerate(w)))
            for w in re.findall("[IXYZ]{17}", path.read_text())]


def sp(u, v):
    return ((u[0] & v[1]).bit_count() + (u[1] & v[0]).bit_count()) & 1


def krawtchouk(n, j, i):
    return sum((-1) ** a * 3 ** (j - a) * comb(i, a) * comb(n - i, j - a) for a in range(j + 1))


def analyze(n, gens):
    mask, r = (1 << n) - 1, len(gens)
    assert not any(sp(a, b) for a in gens for b in gens)
    words = [0]
    for x, z in gens:
        words += [w ^ (x | z << n) for w in words]
    code = set(words)
    assert len(code) == 2 ** r

    def wt(v):
        return ((v | v >> n) & mask).bit_count()

    a = Counter(map(wt, words))
    b = [sum(krawtchouk(n, j, i) * c for i, c in a.items()) // 2 ** r for j in range(n + 1)]
    distance = next(j for j in range(1, n + 1) if b[j] > a[j])
    assert distance == 5
    # A greedy choice by weight gives generators of smallest total weight,
    # and also makes the largest generator weight as small as possible.
    pivots, weights = {}, []
    for v in sorted(words[1:], key=wt):
        u = v
        while u and u.bit_length() in pivots:
            u ^= pivots[u.bit_length()]
        if u:
            pivots[u.bit_length()] = u
            weights.append(wt(v))
    assert len(weights) == r
    # Multiplication by a primitive element of F4 permutes X, Y, Z on every qubit.
    linear = all((v >> n | ((v & mask) ^ v >> n) << n) in code for v in words)
    return code, {
        "Rate k/n": f"{(n - r) / n:.3f}",
        "Stabilizer generators": r,
        "Syndromes": 2 ** r,
        "Errors on at most two qubits": 1 + 3 * n + 9 * comb(n, 2),
        "Smallest stabilizer weight": min(w for w in a if w),
        "Largest generator weight": max(weights),
        "Gates per round": sum(weights),
        "Linear over F4": "Yes" if linear else "No",
    }


c17, t17 = analyze(17, paulis(HERE / "generators.txt"))
c185, t185 = analyze(18, matrix("18-5.txt"))
c186, t186 = analyze(18, matrix("18-6.txt"))
assert c186 < c185  # the [[18,5,5]] code adds one stabilizer to the [[18,6,5]] code
print(f"{'':30}{'[[17,5,5]]':>12}{'[[18,5,5]]':>12}{'[[18,6,5]]':>12}")
for key in t17:
    print(f"{key:30}{t17[key]:>12}{t185[key]:>12}{t186[key]:>12}")
assert [list(t.values()) for t in (t17, t185, t186)] == [
    ["0.294", 12, 4096, 1276, 8, 8, 96, "No"],
    ["0.278", 13, 8192, 1432, 5, 9, 99, "No"],
    ["0.333", 12, 4096, 1432, 10, 10, 120, "Yes"]]
print("PASS: agrees with Table 9")
