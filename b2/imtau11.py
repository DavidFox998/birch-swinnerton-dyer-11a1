#!/usr/bin/env python3
"""Im(tau) for 11a1 by two independent routes at ~100 digits.
Route A: PARI ellperiods at real_precision 100, tau = w1/w2.
Route B: solve j(-1/2 + i t) = c4^3/Delta = -122023936/161051 exactly,
via the q-expansion j = E4^3 / Delta_q (q = -exp(-2 pi t), real)."""
from mpmath import mp, mpf, pi, exp, findroot
mp.dps = 100

# Route B
jtar = mpf(-122023936) / mpf(161051)
def j_of_t(t):
    q = -exp(-2 * pi * t)
    E4 = 1 + 240 * mp.nsum
    s = mpf(0)
    qn = q
    for n in range(1, 60):
        s += (mpf(n) ** 3 / (1 - qn)) * q ** 0  # placeholder, replaced below
        qn *= q
    return s
# cleaner: E4 = 1 + 240 * sum_{n>=1} sigma_3(n) q^n ; Delta = q * prod (1-q^n)^24
def j_of_t2(t):
    q = -exp(-2 * pi * t)
    sig = mpf(0)
    qn = q
    for n in range(1, 80):
        d3 = sum(d ** 3 for d in range(1, n + 1) if n % d == 0)
        sig += d3 * qn
        qn *= q
        if abs(qn) < mpf(10) ** (-110):
            break
    E4 = 1 + 240 * sig
    pr = mpf(1)
    qn = q
    for n in range(1, 80):
        pr *= (1 - qn) ** 24
        qn *= q
        if abs(qn) < mpf(10) ** (-110):
            break
    Dq = q * pr
    return E4 ** 3 / Dq
tB = findroot(lambda t: j_of_t2(t) - jtar, mpf('1.149'))
print("Route B (j-solve)  Im(tau) =", mp.nstr(tB, 60))

# Route A
import sys
sys.path.insert(0, '/home/hatch/workspace/bsd-consolidation/descent2/venv/lib/python3.12/site-packages')
from cypari2 import Pari
pari = Pari(); pari.allocatemem(512 * 1024 * 1024)
pari.set_real_precision(100)
E = pari.ellinit([0, -1, 1, -10, -20])
w = pari.ellperiods(E)
tau = w[0] / w[1]
print("Route A (PARI)     Im(tau) =", str(tau.imag())[:65])
print("Route A (PARI)     Re(tau) =", str(tau.real())[:25])
