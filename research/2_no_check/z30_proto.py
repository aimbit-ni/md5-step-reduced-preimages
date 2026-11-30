#!/usr/bin/env python3
"""Discovery 2026-09-25: zero-residual N30 construction (design s5/n30_zero_cfg.txt, padm8 ZEROCHK), prototype.
Bindings: Q5=0 Q6=0 Q7=Q8 Q12=0 Q13=~0 Q15=0 Q16=Q15 Q21=Q22 Q22=~0 Q23=~0 Q25=Q26 (=T_A).
Order: Q0 free; C16->Q1, C29->Q2, C26->Q3, C17->Q17, C27->Q4 (constant), C23->Q19, C19->Q18, C20->Q20 (explicit);
6-block in (Q24, Q10): C28 -> Q9 = c + Q24 - Q10 (exact), C21 -> Q8, C25 -> Q14, C22 -> Q11 (explicit); left: C24, C18.
C18 contains F(Q10,Q9,Q8) (the one hard coupling) -> absorbed (F = Q8 or F = Q9) for candidate generation, true C18 checked.
Targets (N30): Q26 = A, Q27 = D, Q28 = C, Q29 = B.
"""
import random, sys, collections
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '1_one_check'))
import construct as C
MASK = 0xFFFFFFFF; N = MASK
K = C.K + [0xFCEFA3F8]            # K[29]
S = C.S + (9,)                    # s[29] = 9
rotl, rotr, F, G = C.rotl, C.rotr, C.F, C.G
IV = C.IV

def Wn(Q, t):
    return (rotr(Q[t] - Q[t-1], S[t]) - Q[t-4] - (F(Q[t-1], Q[t-2], Q[t-3]) if t < 16 else G(Q[t-1], Q[t-2], Q[t-3])) - K[t]) & MASK
def fwd(Q, t, w):
    return (Q[t-1] + rotl(Q[t-4] + (F(Q[t-1], Q[t-2], Q[t-3]) if t < 16 else G(Q[t-1], Q[t-2], Q[t-3])) + K[t] + w, S[t])) & MASK
def gidx(t): return t if t < 16 else (5*t+1) % 16

def base(T):
    A, B, Cc, D = T
    Q = {-4: IV[0], -1: IV[1], -2: IV[2], -3: IV[3], 26: A, 27: D, 28: Cc, 29: B}
    Q[5] = 0; Q[6] = 0; Q[12] = 0; Q[13] = MASK; Q[15] = 0; Q[16] = 0; Q[21] = MASK; Q[22] = MASK; Q[23] = MASK; Q[25] = A
    return Q

def outer(Q, q0):
    TA, TD, TC, TB = Q[26], Q[27], Q[28], Q[29]
    Q[0] = q0
    Q[1] = fwd(Q, 1, (-K[16]) & MASK)                                   # C16: w16 = -K16
    w29 = (rotr(TB - TC, S[29]) - TA - G(TC, TD, TA) - K[29]) & MASK
    Q[2] = fwd(Q, 2, w29)                                               # C29
    Q[3] = fwd(Q, 3, (1 - TA - K[26]) & MASK)                           # C26: w26 = 1 - TA - K26
    Q[17] = rotl((-Q[2] - Q[3] - K[6] - 1 + K[17]) & MASK, S[17])       # C17: RR(Q17,9)+1-K17 = -Q2-Q3-K6
    Q[4] = (-K[8] - rotr(TD - TA, S[27]) - 1 + TA + K[27]) & MASK       # C27: w27 = w8 = -Q4-K8 (constant)
    Q[19] = (1 - K[23] - Wn_r1(Q, 4) - 0) & MASK                        # placeholder replaced below
    w4 = (rotr(Q[4] - Q[3], S[4]) - Q[0] - F(Q[3], Q[2], Q[1]) - K[4]) & MASK
    Q[19] = (1 - K[23] - w4) & MASK                                     # C23: w23 = -Q19+1-K23 = w4
    w0 = (rotr(Q[0] - Q[-1], S[0]) - Q[-4] - F(Q[-1], Q[-2], Q[-3]) - K[0]) & MASK
    Q[18] = (Q[19] - rotl(w0 + Q[17] + K[19], S[19])) & MASK            # C19: RR(Q19-Q18,20) - Q17 - K19 = w0
    w5 = (rotr((-Q[4]) & MASK, S[5]) - Q[1] - F(Q[4], Q[3], Q[2]) - K[5]) & MASK
    Q[20] = (Q[19] + rotl(w5 + G(Q[19], Q[18], Q[17]) + K[20], S[20])) & MASK   # C20
    return Q

def Wn_r1(Q, t): return 0

def block(Q, q24, q10):
    TA, TD, TC = Q[26], Q[27], Q[28]
    Q[24] = q24; Q[10] = q10
    w28 = (rotr(TC - TD, S[28]) - q24 - (TD & TA) - K[28]) & MASK
    Q[9] = (MASK - K[13] - w28 - q10) & MASK                            # C28: -1-Q9-Q10-K13 = w28
    w21 = (rotr((MASK - Q[20]) & MASK, S[21]) - Q[17] - G(Q[20], Q[19], Q[18]) - K[21]) & MASK
    Q[8] = (rotr(q10 - Q[9], S[10]) - K[10] - w21) & MASK               # C21: RR(Q10-Q9,17) - Q8 - K10 = w21
    Q[7] = Q[8]
    w25 = (rotr(TA - q24, S[25]) + 1 - q24 - K[25]) & MASK
    Q[14] = (rotl(w25 + q10 + K[14], S[14]) - 1) & MASK                 # C25: RR(Q14+1,17) - Q10 - K14 = w25
    w22 = (-Q[18] - (Q[19] | Q[20]) - K[22]) & MASK
    Q[11] = (rotr((-Q[14]) & MASK, S[15]) - Q[14] - K[15] - w22) & MASK # C22: RR(-Q14,22) - Q11 - Q14 - K15 = w22
    return Q

def residuals(Q):
    M = [Wn(Q, j) for j in range(16)]
    return {t: (Wn(Q, t) - M[gidx(t)]) & MASK for t in range(16, 30)}, M

if __name__ == '__main__':
    T = (0x40ae9f56, 0x7e4464d7, 0x21a7ad70, 0x701aafc2)   # E138 target words (A,B,C,D) as N30 state
    rng = random.Random(3); bad = 0
    for it in range(3000):
        Q = outer(base(T), rng.getrandbits(32)); Q = block(Q, rng.getrandbits(32), rng.getrandbits(32))
        r, M = residuals(Q)
        for t, v in r.items():
            if t in (24, 18): continue
            if v != 0: bad += 1; print('nonzero residual C%d' % t); break
    print('formula check: 3000 instances, bad =', bad, '(all equations except C24, C18 must hold)')
