"""Two behaviours at one choice of strengths: a = d = 11/20, b = c = 1/2 in system (10) of
Ganikhodzhaev-Eshmamatova-Muminov-Masharipov, i.e. weights (w_0..w_3) = (1/2, 11/20, 1/2, 11/20).

Run A starts in the convergent set of Proposition 6.1 and checks the bound sum_t (x_0 + x_2) <= 80 (x_0 + x_2)(0).
Run B starts at an entry near e_0 and records every passage with the running Cesaro averages; at the ends
of passages at the odd residents the share x_1/(x_1 + x_3) of the averages should approach
1/(1+rho) or rho/(1+rho), rho = log(1/0.45)/log(1.5) (Proposition 6.2).
Run C records the state of 100 random interior starts (uniform on the simplex, seed 1) after 10^6 steps:
near the edge {1,3} inside the attracting segment Q (both missing types have nonpositive payoff),
near the edge {1,3} outside Q (one missing type has positive payoff and is regrowing from a great depth),
or within 0.01 of a vertex.  This is a snapshot, not a classification of the limit behaviour.

Usage: python3 code/coexistence.py > data/coexistence.tsv
"""
import sys, os, random
from math import log, exp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from logsim import run

w = [0.5, 0.55, 0.5, 0.55]
rho = log(1 / 0.45) / log(1.5)
print(f"# rho = {rho:.6f}; 1/(1+rho) = {1/(1+rho):.6f}; rho/(1+rho) = {rho/(1+rho):.6f}")

# Run A
x0 = [2e-5, 0.5015, 3e-5, 1 - 2e-5 - 0.5015 - 3e-5]
y0 = [log(v) for v in x0]
x = list(x0); tot = 0.0; maxdev = 0.0
print("run\tkind\ttime\tx0\tx1\tx2\tx3\tsum_x0_x2_so_far\tmax_dev_x1_x3")
for t in range(20001):
    tot += x[0] + x[2]
    maxdev = max(maxdev, abs(x[1] - 0.5), abs(x[3] - 0.5))
    if t % 2000 == 0:
        print(f"A\tsample\t{t}\t{x[0]:.6e}\t{x[1]:.9f}\t{x[2]:.6e}\t{x[3]:.9f}\t{tot:.6e}\t{maxdev:.6f}")
    f = [1 + w[i] * x[(i + 1) % 4] - w[(i - 1) % 4] * x[(i - 1) % 4] for i in range(4)]
    x = [x[i] * f[i] for i in range(4)]
print(f"A\tbound\t-\t80*(x0+x2)(0) = {80*(x0[0]+x0[2]):.6e}\tsum over 20001 steps = {tot:.6e}\tmax deviation = {maxdev:.6f}")

# Run B
y0 = [log(1 - 0.008 - exp(-40) - exp(-50)), log(0.008), -50.0, -40.0]
entries, g, l, y, sums = run(w, y0, 0, 30_000_000)
print("run\tentry\ttime\tresident\tD1\tD2\tavg_x0\tavg_x1\tavg_x2\tavg_x3\tshare_x1_in_avg(x1+x3)\tduration_ratio_to_previous_same_parity")
last = {0: None, 1: None}
prevt = None
for n, (t, res, D, xv, avg) in enumerate(entries):
    dur = None if prevt is None else t - prevt[0]
    ratio = ""
    if dur is not None:
        par = prevt[1] % 2
        if last[par]:
            ratio = f"{dur / last[par]:.4f}"
        last[par] = dur
    share = avg[1] / (avg[1] + avg[3]) if t else float('nan')
    print(f"B\t{n}\t{t}\t{res}\t{D[0]:.2f}\t{D[1]:.2f}\t" + "\t".join(f"{v:.4f}" for v in avg) + f"\t{share:.4f}\t{ratio}")
    prevt = (t, res)

# Run C
random.seed(1)
counts = {}
for trial in range(100):
    e = [-log(random.random()) for _ in range(4)]
    s = sum(e); y0 = [log(v / s) for v in e]
    ent, g, l, y, sums = run(w, y0, max(range(4), key=lambda i: y0[i]), 1_000_000)
    xs = [exp(v) for v in y]
    p0 = 0.5 * xs[1] - 0.55 * xs[3]          # payoff of type 0 at the current point
    p2 = 0.5 * xs[3] - 0.55 * xs[1]          # payoff of type 2
    if xs[0] + xs[2] < 1e-12 and min(xs[1], xs[3]) > 0.01:
        kind = "edge{1,3} in Q" if max(p0, p2) <= 0 else "edge{1,3} outside Q (a missing type is regrowing)"
    elif max(xs) > 0.99:
        kind = "near a vertex (cycling)"
    else:
        kind = "other"
    counts[kind] = counts.get(kind, 0) + 1
    print(f"C\t{trial}\t{kind}\tentries={len(ent)}\tfinal x = " + " ".join(f"{v:.3e}" for v in xs)
          + "\tdepths = " + " ".join(f"{-v:.1f}" for v in y) + f"\tpayoffs(0,2) = {p0:+.4f} {p2:+.4f}")
print("C\tsummary\t" + "\t".join(f"{k}: {v}" for k, v in sorted(counts.items())))
