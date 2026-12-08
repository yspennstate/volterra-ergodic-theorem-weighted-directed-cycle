"""Bipartite example after Corollary 8.3: L = {0,1,2}, R = {3,4,5}; row i of L beats column 3+i with
strength a = 0.8 and loses to the other two columns of R with strength b = 0.25; log(1.8) >= 2 * (-log 0.75).
The interaction graph is complete bipartite and contains many overlapping directed cycles.
For every nonempty U the explicit vector of the proof is checked to satisfy (7) on B_{U,U}, the directed
cycles of the interaction graph are listed, and 20 random orbits are iterated.

Usage: python3 code/bipartite.py > data/bipartite.txt
"""
import random, itertools
from math import log
random.seed(3)
a, b, m = 0.8, 0.25, 6
L, R = [0, 1, 2], [3, 4, 5]
assert log(1 + a) >= (len(L) - 1) * (-log(1 - b))
A = [[0.0] * m for _ in range(m)]
for i in L:
    for j in R:
        A[i][j] = a if j == 3 + i else -b
        A[j][i] = -A[i][j]
print("A (rows):"); [print("  ", " ".join(f"{v:+.2f}" for v in row)) for row in A]
B = [[log(1 + A[i][j]) for j in range(m)] for i in range(m)]
# directed cycles (i beats j when A[i][j] > 0)
cyc = set()
for k in range(3, m + 1):
    for perm in itertools.permutations(range(m), k):
        if perm[0] == min(perm) and all(A[perm[t]][perm[(t + 1) % k]] > 0 for t in range(k)):
            cyc.add(perm)
print("number of directed cycles:", len(cyc), " e.g.", sorted(cyc)[:6])
bad = 0
for r in range(1, m + 1):
    for U in itertools.combinations(range(m), r):
        UL = [i for i in U if i in L]; UR = [j for j in U if j in R]
        p = None
        if not UL or not UR:
            p = {U[0]: 1.0}
        else:
            for j in UR:
                if all(A[i][j] <= 0 for i in UL):
                    p = {j: 1.0}; break
            if p is None:
                p = {i: 1.0 / len(UL) for i in UL}
        vals = [sum(p.get(i, 0) * B[i][j] for i in U) for j in U]
        if min(vals) < -1e-12:
            bad += 1; print("FAIL", U, p, vals)
print("faces checked:", 2 ** m - 1, "failures:", bad)
for trial in range(20):
    e = [random.expovariate(1) for _ in range(m)]; s = sum(e); x = [v / s for v in e]
    hist = []
    for t in range(100000):
        f = [1 + sum(A[i][j] * x[j] for j in range(m)) for i in range(m)]
        x = [x[i] * f[i] for i in range(m)]
        if t >= 99000: hist.append(x)
    drift = max(abs(hist[-1][i] - hist[0][i]) for i in range(m))
    print(f"orbit {trial}: x(1e5) = " + " ".join(f"{v:.4f}" for v in x) + f"   max change over last 1000 steps = {drift:.2e}")
