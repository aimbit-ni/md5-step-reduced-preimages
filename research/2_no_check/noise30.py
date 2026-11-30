#!/usr/bin/env python3
"""Discovery 2026-09-25: joint carry noise of the N30 2x2 core (unknowns Q24, Q10; equations C24 and C18 with the mux
F(Q10,Q9,Q8) absorbed as Q8 (variant A) or Q9 (variant B)), linearised mod N = 2^32-1."""
import random, sys, collections, math
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z30_proto as Z
MASK = 0xFFFFFFFF; N = MASK
K, S, F, G = Z.K, Z.S, Z.F, Z.G
def rrN(x, s): return (x % N) * pow(2, 32 - s, N) % N
def rlN(x, s): return (x % N) * pow(2, s, N) % N

def ideal(Q, q24, q10, var):
    """mod-N ideal of (E1 = C24 residual, E2 = C18 residual with absorbed mux); ~x -> -x, subtraction/addition exact mod N."""
    TA, TD, TC = Q[26], Q[27], Q[28]
    w28 = (rrN(TC - TD, S[28]) - q24 - (TD & TA) - K[28]) % N
    q9 = (-1 - K[13] - w28 - q10) % N
    w21 = (rrN(-Q[20], S[21]) - Q[17] - G(Q[20], Q[19], Q[18]) - K[21]) % N      # RR(~Q20) -> RR(-Q20) mod N
    q8 = (rrN(q10 - q9, S[10]) - K[10] - w21) % N
    w25 = (rrN(TA - q24, S[25]) + 1 - q24 - K[25]) % N
    q14 = (rlN(w25 + q10 + K[14], S[14]) - 1) % N
    w22 = (-Q[18] - (Q[19] | Q[20]) - K[22]) % N
    q11 = (rrN(-q14, S[15]) - q14 - K[15] - w22) % N
    # E1: C24: w24 - w9 ; w24 = RR(Q24+1,5) - Q20 + 1 - K24 ; w9 = RR(Q9-Q8,12) - Q8 - K9
    e1 = (rrN(q24 + 1, S[24]) - Q[20] + 1 - K[24] - (rrN(q9 - q8, S[9]) - q8 - K[9])) % N
    # E2: C18: w18 - w11 ; w18 = RR(Q18-Q17,14) - Q14 - K18 ; w11 = RR(Q11-Q10,22) - Q8 - Fabs - K11
    fabs = q8 if var == 'A' else q9
    e2 = (rrN(Q[18] - Q[17], S[18]) - q14 - K[18] - (rrN(q11 - q10, S[11]) - q8 - fabs - K[11])) % N
    return e1, e2

def true_abs(Q, var):
    """true (mod 2^32) residuals with the absorbed mux, after Z.block has set the registers"""
    M9 = Z.Wn(Q, 9); M11_abs = (rotr_(Q[11] - Q[10], S[11]) - Q[8] - (Q[8] if var == 'A' else Q[9]) - K[11]) & MASK
    e1 = (Z.Wn(Q, 24) - M9) & MASK
    e2 = (Z.Wn(Q, 18) - M11_abs) & MASK
    return e1, e2
def rotr_(x, s): return Z.rotr(x & MASK, s)

if __name__ == '__main__':
    T = (0x40ae9f56, 0x7e4464d7, 0x21a7ad70, 0x701aafc2)
    rng = random.Random(9)
    for var in ('A', 'B'):
        cnt = collections.Counter(); coefs = set(); n = 20000
        for it in range(n):
            Q = Z.outer(Z.base(T), rng.getrandbits(32)); q24, q10 = rng.getrandbits(32), rng.getrandbits(32)
            Qx = Z.block(dict(Q), q24, q10); t1, t2 = true_abs(Qx, var)
            c1, c2 = ideal(Q, 0, 0, var); a1, a2 = ideal(Q, 1, 0, var); b1, b2 = ideal(Q, 0, 1, var)
            a1, a2, b1, b2 = (a1 - c1) % N, (a2 - c2) % N, (b1 - c1) % N, (b2 - c2) % N
            coefs.add((a1, b1, a2, b2))
            i1, i2 = ideal(Q, q24, q10, var)
            cnt[((t1 % N - i1) % N, (t2 % N - i2) % N)] += 1
        top = cnt.most_common(); acc = 0; cov = {}
        for k, (v, c) in enumerate(top, 1):
            acc += c
            if k in (16, 64, 256, 1024, 4096): cov[k] = round(acc / n, 3)
        a1, b1, a2, b2 = list(coefs)[0]; det = (a1 * b2 - a2 * b1) % N
        print(f'variant {var}: coefficient sets={len(coefs)} det={det:08x} gcd(det,N)={math.gcd(det, N)} distinct={len(cnt)} coverage={cov}')
