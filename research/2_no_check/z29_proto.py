#!/usr/bin/env python3
"""Discovery 2026-09-25: zero-residual N29 construction (design from s4/n29_cold_3, padm8 ZEROCHK).
Bindings: Q7=0 Q8=~0 Q12=0 Q13=~0 Q15=0 Q16=~0 Q18=~0 Q19=Q18 Q20=Q19 Q22=Q23 Q23=~0.
Order: C19->Q0, C16->Q1 (constants), Q2 free, C26->Q3, C23->Q4, C20->Q5, C27->Q24 (mux with constant mask
m = T26^T25: 32-wt(m) bit condition on R = f(Q4,Q5), wt(m) bits of Q24 fixed, rest free), C24->Q9, C28->Q10,
5-block {C25,C22,C18,C21,C17} in (Q21,Q11,Q17,Q6 | Q14): explicit in Q14, one equation C17 left.
This prototype checks the formulas: for random Q2/Q24-free-bits/Q14 it builds all registers, then verifies with the
general window formula that every equation C16..C28 holds except C17 (the 5-block equation left to solve), and that
with a Q14 solving C17 the block hashes to the target (checked separately by the C search + reference).
"""
import random, sys
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '1_one_check'))
import construct as C
MASK = 0xFFFFFFFF
K, S = C.K, C.S
rotl, rotr, F, G = C.rotl, C.rotr, C.F, C.G
IV = C.IV  # (A, B, C, D)

def base(T):
    A, B, Cc, D = T
    Q = {-4: IV[0], -1: IV[1], -2: IV[2], -3: IV[3], 25: A, 26: D, 27: Cc, 28: B}
    Q[7] = 0; Q[8] = MASK; Q[12] = 0; Q[13] = MASK; Q[15] = 0; Q[16] = MASK; Q[18] = MASK; Q[19] = MASK
    Q[20] = MASK; Q[23] = MASK; Q[22] = MASK
    return Q

def outer(Q, q2):
    W = lambda t: C.W(Q, t)
    w19 = (1 - K[19]) & MASK                                  # constant (G(~0,Q17,~0) = ~0)
    Q[0] = C.fwd(Q, 0, w19)
    w16 = (MASK - K[16]) & MASK                               # constant (G(0,Q14,~0) = 0)
    Q[1] = C.fwd(Q, 1, w16)
    Q[2] = q2
    w26 = (rotr(Q[26] - Q[25], S[26]) + 1 - Q[25] - K[26]) & MASK
    Q[3] = C.fwd(Q, 3, w26)
    w23 = (2 - K[23]) & MASK
    Q[4] = C.fwd(Q, 4, w23)
    w20 = (2 - K[20]) & MASK
    Q[5] = C.fwd(Q, 5, w20)
    # C27: G(T26,T25,Q24) = R
    w8 = (MASK - Q[4] - Q[5] - K[8]) & MASK                   # RR(~0-0,7) - Q4 - F(0,Q6,Q5)=Q5 ... - K8
    R = (rotr(Q[27] - Q[26], S[27]) + 1 - K[27] - w8) & MASK
    m = Q[26] ^ Q[25]
    cond = ((R ^ Q[25]) & ~m & MASK) == 0
    return R, m, cond

def finish(Q, R, m, q24free, q14):
    Q[24] = ((~(R ^ Q[26]) & m) | (q24free & ~m)) & MASK
    w24 = (rotr(Q[24] + 1, S[24]) + 2 - K[24]) & MASK
    Q[9] = (rotl(w24 + Q[5] + K[9], S[9]) - 1) & MASK
    w28 = (rotr(Q[28] - Q[27], S[28]) - Q[24] - G(Q[27], Q[26], Q[25]) - K[28]) & MASK
    Q[10] = (MASK - Q[9] - K[13] - w28) & MASK
    Q[14] = q14
    Q[21] = (rotr(Q[25] - Q[24], S[25]) - Q[24] - K[25] - rotr(Q[14] + 1, S[14]) + Q[10] + K[14]) & MASK
    Q[11] = (rotr(-Q[14] & MASK, S[15]) - Q[14] - K[15] - rotr(~Q[21] & MASK, S[22]) - 1 + Q[21] + K[22]) & MASK
    t = (rotr(Q[11] - Q[10], S[11]) - (Q[9] | (~Q[10] & MASK)) - K[11] + Q[14] - 1 + K[18]) & MASK
    Q[17] = ~rotl(t, S[18]) & MASK
    Q[6] = (rotr(Q[10] - Q[9], S[10]) - Q[9] - K[10] - rotr(Q[21] + 1, S[21]) + Q[17] - 1 + K[21]) & MASK
    return Q

def residual_c17(Q):
    return (C.W(Q, 17) - C.W(Q, 6)) & MASK

if __name__ == '__main__':
    T = (0x40ae9f56, 0x7e4464d7, 0x21a7ad70, 0x701aafc2)
    rng = random.Random(7)
    ncond = 0; trials = 0; bad = 0; checked = 0
    for it in range(20000):
        Q = base(T); q2 = rng.getrandbits(32); R, m, cond = outer(Q, q2); trials += 1
        # for the formula check, force the condition by adjusting nothing: only check equations where cond holds
        if not cond:
            continue
        ncond += 1
        for rep in range(20):
            Qx = dict(Q); Qx = finish(Qx, R, m, rng.getrandbits(32), rng.getrandbits(32)); checked += 1
            M = C.block_from_Q(Qx)
            for t in range(16, 29):
                if t == 17: continue
                if C.W(Qx, t) != M[C.gidx(t)]: bad += 1; print('mismatch', t); break
    print(f'trials={trials} cond_hits={ncond} (expect ~{trials/2**(32-bin((0x701aafc2^0x40ae9f56)).count("1")):.2f}) checked={checked} bad={bad}')
