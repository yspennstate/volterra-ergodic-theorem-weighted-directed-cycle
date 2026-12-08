"""Balanced four-cycle, all strengths 1/2 (Theorem 1.2).  Start (0.4, 0.3, 0.2, 0.1).

Log-coordinate run: at each entry we print log F_{0,2} and log F_{1,3} (both must decrease to -infinity),
the depths, the ratio of the new last depth to the depth two passages earlier (prediction
log 2/log 1.5 = 1.7095), and the running Cesaro averages, which keep oscillating.
For contrast, a plain double-precision run without logarithms is iterated until a coordinate
reaches subnormal numbers; the state then stops changing near a vertex, a numerical artefact.

Usage: python3 code/balanced.py > data/balanced.tsv
"""
import sys, os
from math import log, exp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from logsim import run

w = [0.5] * 4
x0 = [0.4, 0.3, 0.2, 0.1]
y0 = [log(v) for v in x0]
# pick the resident and start the passage bookkeeping at the first entry: run until a passage pattern forms
entries, g, l, y, sums = run(w, y0, 0, 20_000_000)
p = 0.5  # p^I = (1/2, 1/2) on each parity class for equal strengths
print("entry\ttime\tresident\tD1\tD2\tlogF02\tlogF13\tratio_last_depth_to_two_back\tavg0\tavg1\tavg2\tavg3")
lastD = []
for n, (t, res, D, xv, avg) in enumerate(entries):
    # reconstruct the logs at entry from the depths: resident ~ log(1 - small), x_v given
    m = 4
    logs = {}
    logs[(res - 1) % m] = -D[0]; logs[(res - 2) % m] = -D[1]; logs[(res + 1) % m] = log(xv)
    logs[res] = log(max(1e-300, 1 - xv - exp(-D[0]) - exp(-D[1])))
    F02 = 0.5 * (logs[0] - log(p)) + 0.5 * (logs[2] - log(p))
    F13 = 0.5 * (logs[1] - log(p)) + 0.5 * (logs[3] - log(p))
    ratio = ""
    if len(lastD) >= 2 and lastD[-2] > 0:
        ratio = f"{D[-1] / lastD[-2]:.4f}"
    lastD.append(D[-1])
    print(f"{n}\t{t}\t{res}\t{D[0]:.2f}\t{D[1]:.2f}\t{F02:.3f}\t{F13:.3f}\t{ratio}\t" + "\t".join(f"{v:.4f}" for v in avg))

print("# plain floating-point run (no logarithms), for contrast")
x = list(x0)
for t in range(5_000_000):
    f = [1 + w[i] * x[(i + 1) % 4] - w[(i - 1) % 4] * x[(i - 1) % 4] for i in range(4)]
    xn = [x[i] * f[i] for i in range(4)]
    if xn == x:
        print(f"# plain run: the state stops changing at step {t}; x = {x}")
        print("# (subnormal coordinates are rounded back to themselves: a false fixed point near e_0)")
        break
    x = xn
else:
    print("# plain run: state still changing after 5e6 steps")
