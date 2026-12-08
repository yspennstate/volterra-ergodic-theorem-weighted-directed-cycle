"""Run the explicit rational point x = (124/125 - 2h, 1/125, h, h), h = 2^-150000, of Proposition 6.3
in log coordinates and compare each passage with the passage estimate (6).

Usage: python3 code/rational_point.py [steps] > data/rational_point.tsv   (default 20,000,000 steps)
"""
import sys, os
from math import log, log1p
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from logsim import run

steps = int(sys.argv[1]) if len(sys.argv) > 1 else 20_000_000
w = [0.5, 0.55, 0.5, 0.55]
lh = -150000 * log(2)
y0 = [log1p(-1/125), log(1/125), lh, lh]     # 2h is invisible next to 124/125 in double precision
entries, g, l, y, sums = run(w, y0, 0, steps)
m = 4
print("entry\ttime\tresident\tD1\tD2\tx_v\tduration\tpred_duration\tnew_last_depth\tpred_r_i_D1")
prev = None
for n, (t, res, D, xv, avg) in enumerate(entries):
    if prev is None:
        print(f"{n}\t{t}\t{res}\t{D[0]:.3f}\t{D[1]:.3f}\t{xv:.5f}\t\t\t\t")
    else:
        pt, pres, pD = prev[0], prev[1], prev[2]
        pred_T = pD[0] / g[(pres - 1) % m]
        pred_depth = l[pres] / g[(pres - 1) % m] * pD[0]
        print(f"{n}\t{t}\t{res}\t{D[0]:.3f}\t{D[1]:.3f}\t{xv:.5f}\t{t-pt}\t{pred_T:.1f}\t{D[-1]:.3f}\t{pred_depth:.3f}")
    prev = (t, res, D)
print(f"# steps run: {steps}; final depths: " + " ".join(f"{-v:.3f}" for v in y))
