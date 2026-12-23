"""Bateman-Horn (Hardy-Littlewood) prediction for A1(x), A2(x) of Erdos #1065.
For a fixed even a, #{q<=y : q and a*q+1 both prime} ~ C(a) * int_2^y dt / (log t * log(a t + 1)),
C(a) = 2*C2 * prod_{p | a, p odd} (p-1)/(p-2),  C2 = twin prime constant.
A1(x) ~ sum_{u>=1} C(2^u) I(2^u, (x-1)/2^u);  A2(x)-A1(x) ~ sum_{u>=1,v>=1} C(2^u 3^v) I(.)  (C = 4*C2 there).
Heuristic only (summing over u, v is not justified); it is a comparison, not a theorem."""
import math, sys
C2 = 0.6601618158468695739
def I(a, y, steps=4000):
    if y <= 2: return 0.0
    # integrate in s = log t from log 2 to log y (Simpson)
    lo, hi = math.log(2.0), math.log(y)
    n = steps if steps % 2 == 0 else steps + 1
    h = (hi - lo) / n
    f = lambda s: math.exp(s) / (s * math.log(a * math.exp(s) + 1))
    tot = f(lo) + f(hi)
    for i in range(1, n):
        tot += (4 if i % 2 else 2) * f(lo + i * h)
    return tot * h / 3
def pred(x):
    A1 = add = 0.0
    a2 = 2
    while a2 < x:
        A1 += 2 * C2 * I(a2, (x - 1) / a2)
        a = a2 * 3
        while a < x:
            add += 4 * C2 * I(a, (x - 1) / a)
            a *= 3
        a2 *= 2
    return A1, A1 + add
if __name__ == "__main__":
    obs = {10**6: (9287, 20479), 10**7: (65061, 140205), 10**8: (481051, 1021854),
           10**9: (3699082, 7787021), 10**10: (29343529, 61372660), 10**11: (238497904, 496298719)}
    for e in range(6, 13):
        x = 10**e; p1, p2 = pred(x)
        o = obs.get(x)
        s = f"x=10^{e}: predicted A1={p1:,.0f} A2={p2:,.0f}"
        if o: s += f" | observed A1={o[0]:,} ({o[0]/p1:.4f}) A2={o[1]:,} ({o[1]/p2:.4f})"
        print(s)
