#!/usr/bin/env python3
"""B2 coefficients: A(n) for Sym^2 f_11, exact integers, in-house.
Good p: local factor 1/((1-a2 X)(1-pX)(1-b2 X)), {a,b} Satake of f,
e1 = ap^2 - p, e2 = p*ap^2 - p^2, e3 = p^3; A(p^k) by the order-3
recurrence. p = 11 (split Steinberg): A(11^k) = 1.
G0 gate: agreement with PARI lfunan(lfunsympow(E,2)) for n <= 5000."""
import json, sys
sys.path.insert(0, '/home/hatch/workspace/bsd-consolidation/descent2/venv/lib/python3.12/site-packages')
from cypari2 import Pari
pari = Pari(); pari.allocatemem(512 * 1024 * 1024)
E = pari.ellinit([0, -1, 1, -10, -20])
NMAX = 600_000
spf = list(range(NMAX + 1))
for i in range(2, int(NMAX ** 0.5) + 1):
    if spf[i] == i:
        for j in range(i * i, NMAX + 1, i):
            if spf[j] == j:
                spf[j] = i
def A_pk(p, k):
    if p == 11:
        return 1
    if k == 0:
        return 1
    ap = int(pari.ellap(E, p))
    e1 = ap * ap - p
    e2 = p * ap * ap - p * p
    e3 = p ** 3
    a = [1, e1]
    for j in range(2, k + 1):
        a.append(e1 * a[j - 1] - e2 * a[j - 2] + (e3 * a[j - 3] if j >= 3 else 0))
    return a[k]
A = [0] * (NMAX + 1)
A[1] = 1
for n in range(2, NMAX + 1):
    p = spf[n]
    m, k = n, 0
    while m % p == 0:
        m //= p; k += 1
    A[n] = A_pk(p, k) * A[m]
# G0 gate vs PARI
Ls = pari.lfunsympow(E, 2)
an = pari.lfunan(Ls, 5000)
bad = [n for n in range(1, 5001) if A[n] != int(an[n - 1])]
print("G0: mismatches for n <= 5000:", len(bad), bad[:5])
assert not bad
pari.set_real_precision(50)
Pi = pari.pi()
def gL(s):
    return Pi ** (-(3 * s + 1) / 2) * pari.gamma(s / 2) ** 2 * pari.gamma((s + 1) / 2)
eps = (121 * gL(2) * pari.lfun(Ls, 2)) / (pari.sqrt(121) * gL(1) * pari.lfun(Ls, 1))
print("FE sign epsilon = Lambda(2)/Lambda(1) =", str(eps)[:25])
json.dump({str(n): A[n] for n in range(1, NMAX + 1)}, open('/home/hatch/workspace/bsd-consolidation/jump-11a1/b2/coeffs11.json', 'w'))
print("coeffs banked to 600000; A(1..8) =", A[1:9])
