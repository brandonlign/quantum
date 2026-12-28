"""Check the codes found by search17.cpp and compare them with the paper's code.

Reads search17_logs/seed*.txt, the output of ./search17 SEED for seeds 1 to 20.
Each code found is checked to be a pure [[17,5]] code of distance at least five.
It is then tested for equivalence to the code in generators.txt (qubit
permutations together with permutations of X, Y, Z on each qubit) by comparing
canonical graphs. Needs pynauty; run without -O.
"""
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import median

from pynauty import Graph, autgrp, certificate

if sys.flags.optimize:
    raise RuntimeError("Run without -O: this check uses assertions")

HERE = Path(__file__).resolve().parent
N = 17
MASK = (1 << N) - 1


def enc(word):
    return sum((c in "XY") << i | (c in "ZY") << (N + i) for i, c in enumerate(word))


def wt(v):
    return ((v | v >> N) & MASK).bit_count()


def sp(u, v):
    return ((u & MASK & v >> N).bit_count() + (u >> N & v & MASK).bit_count()) & 1


def rank(words):
    pivots = {}
    for w in words:
        while w:
            h = w.bit_length()
            if h not in pivots:
                pivots[h] = w
                break
            w ^= pivots[h]
    return len(pivots)


def invariants(rows):
    """Return (weight enumerator, symmetry group order, canonical graph)."""
    assert len(rows) == rank(rows) == 12
    assert not any(sp(a, b) for a, b in combinations(rows, 2))
    letters = [[1 << i, 1 << N + i, 1 << i | 1 << N + i] for i in range(N)]
    errors = [0] + [p for q in letters for p in q]
    errors += [a ^ b for q, r in combinations(letters, 2) for a in q for b in r]
    syndromes = {tuple(sp(e, r) for r in rows) for e in errors}
    assert len(errors) == len(syndromes) == 1276  # pure, distance at least five

    code = [0]
    for r in rows:
        code += [r ^ w for w in code]
    weights = Counter(map(wt, code))
    # The lightest weight classes that together span the code.
    words = []
    for w in sorted(weights)[1:]:
        words += [v for v in code if wt(v) == w]
        if rank(words) == 12:
            break
    # Vertices: qubits, then three letters per qubit, then the chosen words.
    adjacency = {i: [N + 3 * i + p for p in range(3)] for i in range(N)}
    for k, v in enumerate(words):
        adjacency[4 * N + k] = [N + 3 * i + (v >> i & 1 | (v >> N + i & 1) << 1) - 1
                                for i in range(N) if (v >> i | v >> N + i) & 1]
    size = 4 * N + len(words)
    graph = Graph(size, adjacency_dict=adjacency,
                  vertex_coloring=[set(range(N)), set(range(N, 4 * N)), set(range(4 * N, size))])
    group = autgrp(graph)
    return tuple(sorted(weights.items())), round(group[1] * 10 ** group[2]), certificate(graph)


reference = invariants([enc(w.lstrip("+")) for w in (HERE / "generators.txt").read_text().split()])
logs = sorted((HERE / "search17_logs").glob("seed*.txt"))
assert len(logs) == 20
found, equal = [], 0
for log in logs:
    hits = [line for line in log.read_text().splitlines() if line.startswith("HIT")]
    if not hits:
        print(f"{log.stem}: no code in 50,000,000 candidates")
        continue
    head, rows = hits[0].split(":")
    candidates = int(head.split("cand=")[1].split()[0])
    result = invariants(list(map(int, rows.split())))
    same = result == reference
    equal += same
    found.append(candidates)
    print(f"{log.stem}: pure distance-five code after {candidates:,} candidates, "
          f"{'equivalent' if same else 'not equivalent'} to the paper's code "
          f"(symmetry group of order {result[1]})")
assert (len(found), equal, median(found)) == (7, 5, 6608582)
print(f"PASS: {len(found)} of {len(logs)} runs found a code, median {median(found):,} candidates; "
      f"{equal} are equivalent to the paper's code")
