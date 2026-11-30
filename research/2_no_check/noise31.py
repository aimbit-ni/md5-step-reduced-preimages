#!/usr/bin/env python3
"""Discovery 2026-09-25: joint carry noise of the N31 2x2 core (unknowns Q9, Q10; residual equations C25 and C18 with the
hard mux F(Q10,Q9,Q8) absorbed as Q8 (variant A) or Q9 (variant B)); the second mux F(Q9,Q8,Q7) = Q7 ^ (Q9 & D) enters as a
constant f2 (in the solver: f2 = Q7 ^ g for a guessed g = Q9 & D). Linearised mod N = 2^32-1."""
import random, sys, collections, math
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z31_proto as Z
MASK = 0xFFFFFFFF; N = MASK
K, S, F = Z.K, Z.S, Z.F
def rrN(x, s): return (x % N) * pow(2, 32 - s, N) % N
def rlN(x, s): return (x % N) * pow(2, s, N) % N

def ideal(Q, q9, q10, var, f2):
    A, D = Q[27], Q[28]
    q24 = (rlN(rrN(q9 - Q[8], S[9]) - Q[5] - F(Q[8], Q[7], Q[6]) - K[9] - 2 + K[24], S[24]) - 1) % N
    q11 = (q24 - q9 - K[13] - Z.rotr(D - A, S[28]) + (A & Q[26]) + K[28]) % N
    q21 = (rlN(rrN(q10 - q9, S[10]) - Q[6] - f2 - K[10] + Q[17] - 1 + K[21], S[21]) - 1) % N
    q14 = (Q[15] - rlN(rrN(-q21, S[22]) - Q[18] - q21 - K[22] + q11 - 1 + K[15], S[15])) % N
    e1 = (rrN(Q[26] - q24, S[25]) - q21 - q24 - K[25] - (rrN(q14 + 1, S[14]) - q10 + 1 - K[14])) % N
    fabs = Q[8] if var == 'A' else q9
    e2 = (rrN(Q[18] - Q[17], S[18]) - q14 - (Q[17] & Q[15]) - K[18] - (rrN(q11 - q10, S[11]) - Q[7] - fabs - K[11])) % N
    return e1, e2

def true_abs(Q, var):
    m11 = (Z.rotr(Q[11] - Q[10], S[11]) - Q[7] - (Q[8] if var == 'A' else Q[9]) - K[11]) & MASK
    return (Z.Wn(Q, 25) - Z.Wn(Q, 14)) & MASK, (Z.Wn(Q, 18) - m11) & MASK

if __name__ == '__main__':
    T = (0x40ae9f56, 0x7e4464d7, 0x21a7ad70, 0x701aafc2)
    rng = random.Random(9); n = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    outers = []
    while len(outers) < 200:           # a pool of valid outer states (C19 condition), reused with fresh Q17 free bits
        Q = Z.outer_a(Z.base(T), rng.getrandbits(32), rng.getrandbits(32))
        if bin(Q[15]).count('1') <= 8: outers.append(Q)
    for var in ('A', 'B'):
        cnt = collections.Counter(); coefs = set()
        for it in range(n):
            Q = dict(rng.choice(outers)); Z.random_outer(Q, rng)
            q9, q10 = rng.getrandbits(32), rng.getrandbits(32)
            Qx = Z.block(dict(Q), q9, q10); f2 = F(q9, Q[8], Q[7]); t1, t2 = true_abs(Qx, var)
            c1, c2 = ideal(Q, 0, 0, var, f2); a1, a2 = ideal(Q, 1, 0, var, f2); b1, b2 = ideal(Q, 0, 1, var, f2)
            coefs.add(((a1 - c1) % N, (b1 - c1) % N, (a2 - c2) % N, (b2 - c2) % N))
            i1, i2 = ideal(Q, q9, q10, var, f2)
            cnt[((t1 % N - i1) % N, (t2 % N - i2) % N)] += 1
        top = cnt.most_common(); acc = 0; cov = {}
        for k, (v, c) in enumerate(top, 1):
            acc += c
            if k in (16, 64, 256, 1024, 4096): cov[k] = round(acc / n, 3)
        a1, b1, a2, b2 = list(coefs)[0]; det = (a1 * b2 - a2 * b1) % N
        print(f'variant {var}: n={n} coefficient sets={len(coefs)} det={det:08x} gcd(det,N)={math.gcd(det, N)} '
              f'distinct={len(cnt)} coverage={cov} top3={[(hex(a), hex(b), c) for (a, b), c in top[:3]]}', flush=True)
