#!/usr/bin/env python3
"""Discovery 2026-09-25: carry-noise distribution of the 5-block of the zero-residual N29 design, linearised mod N = 2^32-1.
For random instances with a planted Q14 = q*, the chain Q14 -> Q21 -> Q11 -> Q17 -> Q6 -> f (C17) is evaluated exactly
(mod 2^32) and 'ideally' mod N (rotations = multiplication by powers of two, no carries). f_N(q) = lam*q + beta mod N;
the true solution satisfies lam*q* + beta = nu (mod N) with nu = accumulated carry noise. Reported: distribution of nu,
share covered by the most frequent values (= cost of a direct solver that tries the top-k nu values)."""
import random, sys, collections
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z29_proto as Z
MASK = 0xFFFFFFFF; N = MASK
K, S = Z.K, Z.S

def rrN(x, s): return (x * pow(2, 32 - s, N)) % N
def rlN(x, s): return (x * pow(2, s, N)) % N

def chainN(Q, q):
    """ideal mod-N version of finish()+residual for Q14 = q (Q9,Q10,Q24,Q5,Q2,Q3,Q4 taken from Q, true values)."""
    q21 = (rrN(Q[25] - Q[24], S[25]) - Q[24] - K[25] - rrN(q + 1, S[14]) + Q[10] + K[14]) % N
    q11 = (rrN(-q, S[15]) - q - K[15] - rrN(-q21 - 1, S[22]) - 1 + q21 + K[22]) % N   # ~x = -1-x exactly (mod 2^32); mod N: ~x = -x
    t = (rrN(q11 - Q[10], S[11]) - (Q[9] | (~Q[10] & MASK)) - K[11] + q - 1 + K[18]) % N
    q17 = (-1 - rlN(t, S[18])) % N
    q6 = (rrN(Q[10] - Q[9], S[10]) - Q[9] - K[10] - rrN(q21 + 1, S[21]) + q17 - 1 + K[21]) % N
    w17 = (rrN(q17 + 1, S[17]) + 1 - q - K[17]) % N
    w6 = (rrN(q6 - Q[5], S[6]) - Q[2] - Z.F(Q[5], Q[4], Q[3]) - K[6]) % N
    return (w17 - w6) % N

if __name__ == '__main__':
    T = (0x40ae9f56, 0x7e4464d7, 0x21a7ad70, 0x701aafc2)
    rng = random.Random(5); cnt = collections.Counter(); n = 0; lamset = set()
    for it in range(40000):
        Q = Z.base(T); R, m, cond = Z.outer(Q, rng.getrandbits(32))
        qs = rng.getrandbits(32); Qx = Z.finish(dict(Q), R, m, rng.getrandbits(32), qs)
        # planted: shift the C17 constant so that qs is a solution -> f_true(qs) = 0 means residual r0 := f(qs) is the shift
        r0 = Z.residual_c17(Qx)                       # true value at qs
        b = chainN(Qx, 0); lam = (chainN(Qx, 1) - b) % N; lamset.add(lam)
        ideal = (lam * qs + b) % N
        nu = (r0 - ideal) % N                         # noise: true minus ideal (both relative to the same instance)
        cnt[nu] += 1; n += 1
    top = cnt.most_common()
    acc = 0; cover = {}
    for k, (v, c) in enumerate(top, 1):
        acc += c
        for thr in (1, 16, 64, 256, 1024, 4096):
            if k == thr: cover[thr] = acc / n
    print(f'instances={n} distinct_nu={len(cnt)} lambda_values={len(lamset)} lam={[hex(l) for l in list(lamset)[:3]]}')
    print('coverage by top-k nu values:', {k: round(v, 4) for k, v in cover.items()})
    print('most common:', [(hex(v), c) for v, c in top[:8]])
