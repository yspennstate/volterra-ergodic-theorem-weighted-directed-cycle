"""Logarithmic test (2), block multipliers and balance for the examples in the paper.

Usage: python3 code/tests.py > data/tests.txt
Weights are listed as (w_0, ..., w_{m-1}); type i beats type i+1 with strength w_i.
"""
from math import log, prod
from fractions import Fraction as F

def g(w): return log(1 + w)
def l(w): return -log(1 - w)

def report(name, w):
    m = len(w)
    w = [float(x) for x in w]
    print(f"== {name}: m={m}, w={w}")
    r = [l(w[i]) / g(w[(i - 1) % m]) for i in range(m)]
    print("   r_i = l_i/g_(i-1):", " ".join(f"{x:.6f}" for x in r))
    if m % 2:
        print(f"   odd m: R = prod l / prod g = {prod(l(x) for x in w)/prod(g(x) for x in w):.6f} (>1, test fails)")
        return
    for c in (0, 1):
        I = [i for i in range(m) if i % 2 == c]
        J = [j for j in range(m) if j % 2 != c]
        lhs = prod(g(w[i]) for i in I); rhs = prod(l(w[j]) for j in J)
        print(f"   class I={I}: prod g_I = {lhs:.6f}, prod l_(not I) = {rhs:.6f}, difference = {lhs-rhs:+.3e}",
              "PASS" if lhs >= rhs - 1e-15 else "fail")
    for b in (0, 1):
        Rb = prod(r[i] for i in range(m) if i % 2 == b)
        print(f"   block multiplier R_{b} = prod_(i = {b} mod 2) r_i = {Rb:.6f}")
    pe = prod(w[0::2]); po = prod(w[1::2])
    print(f"   prod w_even = {pe:.6f}, prod w_odd = {po:.6f}", "(balanced)" if abs(pe - po) < 1e-15 else "(unbalanced)")

report("equality example", [F(1,2), F(1,3), F(1,2), F(1,3)])
print("   exact equality: g(1/2) = log(3/2) and l(1/3) = -log(2/3) = log(3/2), so g0*g2 = l1*l3 exactly")
report("all one half", [0.5] * 4)
report("coexistence example a=d=11/20, b=c=1/2, weights (b,d,c,a)", [0.5, 0.55, 0.5, 0.55])
report("hexagon (0.6,0.5)x3", [0.6, 0.5] * 3)
report("triangle 1/2", [0.5] * 3)
rho = l(0.55) / g(0.5)
print(f"== oscillation constants for the coexistence example: rho = r_1 = r_3 = {rho:.6f},"
      f" 1/(1+rho) = {1/(1+rho):.6f}, rho/(1+rho) = {rho/(1+rho):.6f}")
print(f"== all-one-half depth ratio per two passages: log 2/log 1.5 = {log(2)/log(1.5):.6f}")
