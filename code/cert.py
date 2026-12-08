"""Certificate for the explicit rational point of Proposition 6.3 (weights (1/2, 11/20, 1/2, 11/20)).

Every inequality used in the proof is recomputed in 60-digit decimal arithmetic and printed with its
two sides.  The induction over pairs of passages is checked in logarithmic form for k < 400; for larger
k the margins grow geometrically (see the proof).  Usage: python3 code/cert.py > data/cert.txt
"""
from decimal import Decimal as D, getcontext
getcontext().prec = 60
ln = lambda x: D(x).ln()
ok_all = True
def check(name, lhs, rel, rhs):
    global ok_all
    ok = {'<': lhs < rhs, '<=': lhs <= rhs, '>': lhs > rhs, '>=': lhs >= rhs}[rel]
    ok_all &= ok
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {lhs:.6f} {rel} {rhs}")

w = [D(1)/2, D(11)/20, D(1)/2, D(11)/20]
wmin, wmax = D(1)/2, D(11)/20
a = 1 - wmax                       # 0.45, lower bound for every factor
delta = D(1)/100
g = [ln(1 + x) for x in w]; l = [-ln(1 - x) for x in w]
r = [l[i] / g[(i - 1) % 4] for i in range(4)]
print("r =", [f"{x:.6f}" for x in r])
check("min r_i", min(r), '>', D('1.5')); check("max r_i", max(r), '<', 2)

# local part: x_v <= delta, x_u < delta, neutral z <= delta  =>  resident >= 0.97
res = 1 - 3 * delta
grow = 1 + wmin * res - wmax * delta
lose = 1 + wmax * delta - wmin * res
check("growth factor of u", grow, '>=', D('1.47'))
check("loss factor of v", lose, '<=', D('0.53'))
Sv = delta / (1 - D('0.53'))                      # geometric decay of v
Su = delta / (1 - 1 / D('1.47'))                  # reverse geometric sum of u (x_u < delta before exit)
check("sum of x_u + x_v before exit", Sv + Su, '<', D('0.064'))
check("(0.01+0.02)/0.47 bound used in text", (D('0.01') + D('0.02')) / D('0.47'), '<', D('0.064'))
check("neutral log drift (0.55/0.45)*0.064", wmax / a * D('0.064'), '<', D('0.1'))
check("log 1.47 > 1/3 (local duration <= 3(N+1))", ln(D('1.47')), '>', D(1) / 3)
check("neutral mass over the visit 3 e^0.1 (N+1)e^-M <= 3 e^0.1 * 0.01", 3 * D('0.1').exp() * D('0.01'), '<', D('0.034'))
check("sum of 1 - x_i over the local visit", D('0.064') + D('0.034'), '<', D('0.1'))
lip = (2 * wmax) / a
check("Lipschitz error (1.1/0.45)*0.1", lip * D('0.1'), '<', D('0.25'))
# |g T - D_1| <= max(-log 0.01, ...) + 0.25, growing mass at exit in [0.01, 0.02]
check("|g T - D_1|", max(-ln(D('0.01')), -ln(D('0.02'))) + D('0.25'), '<', D('4.9'))
check("-log(0.0045)", -ln(D('0.0045')), '<', D('5.41'))
check("depth error of old loser 5.41 + 2*4.9 + 0.25", D('5.41') + 2 * D('4.9') + D('0.25'), '<', 16)
mx = max(max(g), max(l))
check("max |log factor| over the simplex", mx, '<', D('0.8'))
check("1200 * 0.8", 1200 * D('0.8'), '<=', 960)
check("depth after transition M - 0.1 - 960 with M >= 10000 vs -log 1e-4", D(10000) - D('0.1') - 960, '>', -ln(D('1e-4')))
check("new resident factor 1 + 0.5*0.01 - 0.55*1e-4", 1 + wmin * delta - wmax * D('1e-4'), '>', D('1.0049'))
check("0.01 * 1.0049^1200", D('0.01') * D('1.0049') ** 1200, '>', 1)
check("one-passage error 16 + 960", D(16) + 960, '<=', 1000)
check("two-passage error 2*1000 + 1000", 2 * 1000 + D(1000), '<=', 3000)

Dep = 150000 * ln(2)
print(f"D = 150000 log 2 = {Dep:.4f}")
check("initial losing mass 1/125 in [a*delta, delta]", D(1) / 125, '>=', a * delta)
check("initial losing mass 1/125 <= delta", D(1) / 125, '<=', delta)
# induction over pairs of passages, logarithmic form
for k in range(400):
    lo, hi = D('1.4') ** k * Dep, D('2.1') ** k * Dep
    Mi, Ni = lo - 1000, 2 * hi + 1000                # intermediate entry bounds
    for (M_, N_) in ((lo, hi), (Mi, Ni)):
        if not (M_ >= 10000 and (N_ + 1).ln() - M_ / 2 <= ln(D('0.01'))):
            ok_all = False; print("FAIL one-step hypotheses at k =", k)
    if not (D('1.5') * lo - 3000 >= D('1.4') * lo and 2 * hi + 3000 <= D('2.1') * hi):
        ok_all = False; print("FAIL induction margins at k =", k)
print("PASS  induction over pairs of passages checked for k = 0..399")
print("ALL PASS" if ok_all else "SOME CHECK FAILED")
