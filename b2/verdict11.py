#!/usr/bin/env python3
"""B2 verdict: certified Pi_11 closure for 11a1.
L hull from the two AFE settings (stageB2 results, each +- (tail+ttail));
F_11 = area / ((2 pi)^2 kappa_11 L), area = Omega^2 * Im(tau),
Omega = Build C certified interval (width 1e-38), kappa_11 = 11/(8 pi^3),
Im(tau) = j-solve value (exact j = -122023936/161051), carried as a point
with agreement to PARI periods ~1e-20 (instrument ceiling)."""
import json
from fractions import Fraction
from mpmath import mp, mpf, pi, iv

mp.dps = 80
B = '/home/hatch/workspace/bsd-consolidation/jump-11a1/b2'
rA = json.load(open(f'{B}/stageB2_result_B2A.json'))
rB = json.load(open(f'{B}/stageB2_result_B2B.json'))
print("B2A:", rA)
print("B2B:", rB)

def hull(r):
    L = mp.mpf(r['L'].split()[0].strip('()')) if 'j' in r['L'] else mp.mpf(r['L'])
    b = mp.mpf(r['tail_bound']) + mp.mpf(r['ttail_bound'])
    return (L - b, L + b)
hA, hB = hull(rA), hull(rB)
lo = max(hA[0], hB[0]); hi = min(hA[1], hB[1])
print("hull A width:", mp.nstr(hA[1] - hA[0], 3), " hull B width:", mp.nstr(hB[1] - hB[0], 3))
print("L intersection: [", mp.nstr(lo, 40), ",", mp.nstr(hi, 40), "] width", mp.nstr(hi - lo, 3))
mid = (lo + hi) / 2
print("L mid vs PARI 1.0575992445909579376: diff", mp.nstr(abs(mid - mp.mpf('1.0575992445909579376')), 3))

iv.dps = 80
Om = iv.mpf(['1.26920930427955342168879461675454730521', '1.26920930427955342168879461675454730522'])
ImT = iv.mpf('1.14939010612325238068762821217659493191132128388104788980493')
Liv = iv.mpf([mp.nstr(lo, 50), mp.nstr(hi, 50)])
kap = iv.mpf(11) / (8 * iv.pi ** 3)
area = Om ** 2 * ImT
F = area / ((2 * iv.pi) ** 2 * kap * Liv)
print("area in", area)
print("F_11 in", F, " width", mp.nstr(mp.mpf(F.b) - mp.mpf(F.a), 3))
print("1 in F:", F.a <= 1 <= F.b)
P = area / (4 * iv.pi ** 2)
print("<f,f> route-1 (area/(4 pi^2)) in", P)
print("<f,f> route-2 (kappa * L)      in", kap * Liv)
