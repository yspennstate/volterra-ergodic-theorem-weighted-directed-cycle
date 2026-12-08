"""Log-coordinate iteration of the Volterra map on a weighted directed m-cycle.

V_i(x) = x_i (1 + w_i x_{i+1} - w_{i-1} x_{i-1}).  The state is y = log x, so coordinates as small as
2^-150000 are carried exactly in their logarithm; a coordinate below e^-745 contributes 0.0 to the
payoffs, an error far below double precision.  After each step y is shifted by log(sum x), which is 0
up to rounding because the map preserves the simplex.  (A plain floating-point run without logarithms
underflows and appears to converge to a vertex; it should not be used.)

Passages are detected with delta = 0.01 as in the proof: the local part at resident i ends when
x_{i-1} >= delta, and the next entry is the first later time with x_i <= delta; the resident then
becomes i-1.  At every entry we record the depths D_h = -log x_{i-h}, h = 1..m-2, and the running
Cesaro averages.
"""
from math import exp, log

def run(w, y0, res0, steps, delta=0.01, record_every=0, out=None, label=""):
    m = len(w)
    g = [log(1 + v) for v in w]; l = [-log(1 - v) for v in w]
    y = list(y0)
    sums = [0.0] * m
    res = res0; phase = 0
    entries = []
    ld = log(delta)
    def entry(t, x):
        D = [-y[(res - h) % m] for h in range(1, m - 1)]
        entries.append((t, res, D, x[(res + 1) % m], [s / max(t, 1) for s in sums]))
    x = [exp(v) for v in y]
    entry(0, x)
    for t in range(steps):
        for i in range(m):
            sums[i] += x[i]
        if record_every and t % record_every == 0 and out is not None:
            out.write(f"{label}\tsample\t{t}\t" + "\t".join(f"{v:.6g}" for v in x) + "\t"
                      + "\t".join(f"{-v:.6f}" for v in y) + "\n")
        f = [1 + w[i] * x[(i + 1) % m] - w[(i - 1) % m] * x[(i - 1) % m] for i in range(m)]
        for i in range(m):
            y[i] += log(f[i])
        x = [exp(v) for v in y]
        s = sum(x)
        if s != 1.0:
            ls = log(s)
            y = [v - ls for v in y]
            x = [v / s for v in x]
        if phase == 0:
            if y[(res - 1) % m] >= ld:
                phase = 1
        elif y[res] <= ld:
            res = (res - 1) % m; phase = 0
            entry(t + 1, x)
    return entries, g, l, y, sums
