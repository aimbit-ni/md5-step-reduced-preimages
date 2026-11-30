#!/usr/bin/env python3
"""Discovery 2026-09-25: zero-residual N31 construction (design from s8: Q1=TB Q12=O Q13=TB Q16=TB Q19=O Q20=O Q22=TF Q23=O
Q25=TF), prototype and formula check.
Bindings: Q1=Q0, Q12=Q13=~0, Q16=Q15, Q19=Q20=~0, Q22=Q23=~0, Q25=Q26. Targets (N31 state before feed-forward):
Q27=A, Q28=D, Q29=C, Q30=B.
Outer (free Q0, Q26, Q18, plus the Q17 bits where Q15=1): C16->Q15, C29->Q2, C26->Q3, C23->Q4 (w23 const),
C19->Q17 (condition (v&Q15)==(Q18&Q15), Q17 bits under Q15 free), C20->Q5, C17->Q6, C30->Q7, C27->Q8.
6-block in (Q9, Q10): C24->Q24, C28->Q11 (exact), C21->Q21 (holds the mux F(Q9,Q8,Q7) = Q7 ^ (Q9 & D), D = Q8^Q7),
C22->Q14; left: C25 and C18 (C18 holds the hard mux F(Q10,Q9,Q8))."""
import math, random
MASK = 0xFFFFFFFF
K = [int(abs(math.sin(i + 1)) * 2**32) & MASK for i in range(64)]
S = [7, 12, 17, 22] * 4 + [5, 9, 14, 20] * 4
IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
def rotl(x, s): x &= MASK; return ((x << s) | (x >> (32 - s))) & MASK
def rotr(x, s): x &= MASK; return ((x >> s) | (x << (32 - s))) & MASK
def F(x, y, z): return ((x & y) | (~x & z)) & MASK
def G(x, y, z): return ((x & z) | (y & ~z)) & MASK
def fr(Q, t): return F(Q[t-1], Q[t-2], Q[t-3]) if t < 16 else G(Q[t-1], Q[t-2], Q[t-3])
def Wn(Q, t): return (rotr(Q[t] - Q[t-1], S[t]) - Q[t-4] - fr(Q, t) - K[t]) & MASK
def fwd(Q, t, w): return (Q[t-1] + rotl(Q[t-4] + fr(Q, t) + K[t] + w, S[t])) & MASK
def gidx(t): return t if t < 16 else (5*t + 1) % 16

def base(T):
    A, B, C, D = T
    Q = {-4: IV[0], -1: IV[1], -2: IV[2], -3: IV[3], 27: A, 28: D, 29: C, 30: B}
    Q[12] = Q[13] = Q[19] = Q[20] = Q[22] = Q[23] = MASK
    return Q

def outer_a(Q, q0, q26):
    """part fixed by (Q0, Q26)"""
    A, D, C, B = Q[27], Q[28], Q[29], Q[30]
    Q[0] = Q[1] = q0; Q[26] = Q[25] = q26
    Q[15] = Q[16] = (1 - K[16] - Wn(Q, 1)) & MASK                       # C16: w16 = 1 - Q15 - K16
    w29 = (rotr(C - D, S[29]) - q26 - G(D, A, q26) - K[29]) & MASK
    Q[2] = fwd(Q, 2, w29)                                                # C29
    Q[3] = fwd(Q, 3, (1 - q26 - K[26]) & MASK)                           # C26: w26 = 1 - Q26 - K26
    Q[4] = fwd(Q, 4, (2 - K[23]) & MASK)                                 # C23: w23 = 2 - K23
    return Q

def c19_v(Q, q18):
    return (rotr(~q18, S[19]) - Q[15] - K[19] - Wn(Q, 0)) & MASK        # C19: (Q18&Q15)|(Q17&~Q15) = v

def outer_b(Q, q18, q17):
    """rest of the outer part for a valid (Q18, Q17); returns D = Q8 ^ Q7"""
    A, D, C, B = Q[27], Q[28], Q[29], Q[30]
    Q[18] = q18; Q[17] = q17
    Q[5] = fwd(Q, 5, (-Q[15] - (q17 | q18) - K[20]) & MASK)              # C20
    Q[6] = fwd(Q, 6, (rotr(q17 - Q[15], S[17]) + 1 - Q[15] - K[17]) & MASK)   # C17
    Q[7] = fwd(Q, 7, (rotr(B - C, S[30]) - Q[26] - G(C, D, A) - K[30]) & MASK)  # C30
    Q[8] = fwd(Q, 8, (rotr(A - Q[26], S[27]) + 1 - Q[26] - K[27]) & MASK)      # C27
    return Q[8] ^ Q[7]

def random_outer(Q, rng):
    while True:
        q18 = rng.getrandbits(32); v = c19_v(Q, q18)
        if (v & Q[15]) == (q18 & Q[15]):
            q17 = (v & ~Q[15] & MASK) | (rng.getrandbits(32) & Q[15])
            return outer_b(Q, q18, q17)

def block(Q, q9, q10):
    A, D = Q[27], Q[28]
    Q[9] = q9; Q[10] = q10
    Q[24] = (rotl(rotr(q9 - Q[8], S[9]) - Q[5] - F(Q[8], Q[7], Q[6]) - K[9] - 2 + K[24], S[24]) - 1) & MASK   # C24
    Q[11] = (Q[24] - q9 - K[13] - rotr(D - A, S[28]) + (A & Q[26]) + K[28]) & MASK                           # C28
    f2 = F(q9, Q[8], Q[7])                                                                                    # mux 2
    Q[21] = (rotl(rotr(q10 - q9, S[10]) - Q[6] - f2 - K[10] + Q[17] - 1 + K[21], S[21]) - 1) & MASK          # C21
    Q[14] = (Q[15] - rotl(rotr(~Q[21], S[22]) - Q[18] - Q[21] - K[22] + Q[11] - 1 + K[15], S[15])) & MASK     # C22
    return Q

def residuals(Q):
    M = [Wn(Q, j) for j in range(16)]
    return {t: (Wn(Q, t) - M[gidx(t)]) & MASK for t in range(16, 31)}, M

def forward(M, n):
    a, b, c, d = IV
    for t in range(n):
        f = F(b, c, d) if t < 16 else G(b, c, d)
        a, b, c, d = d, (b + rotl(a + f + K[t] + M[gidx(t)], S[t])) & MASK, b, c
    return a, b, c, d

if __name__ == '__main__':
    T = (0x40ae9f56, 0x7e4464d7, 0x21a7ad70, 0x701aafc2)
    rng = random.Random(31); bad = 0; wts = []
    for it in range(3000):
        while True:   # prototype only: Q0 with wt(Q15) <= 8 keeps the C19 condition cheap in Python (C solver: brute force)
            Q = outer_a(base(T), rng.getrandbits(32), rng.getrandbits(32))
            if bin(Q[15]).count('1') <= 8: break
        Dm = random_outer(Q, rng); wts.append(bin(Dm).count('1'))
        Q = block(Q, rng.getrandbits(32), rng.getrandbits(32))
        r, M = residuals(Q)
        for t, v in r.items():
            if t in (25, 18): continue
            if v != 0: bad += 1; print('nonzero residual C%d' % t); break
        # bound registers must be what the design says
        assert Q[1] == Q[0] and Q[16] == Q[15] and Q[25] == Q[26]
    print('formula check: 3000 instances, bad =', bad, '(all equations except C25, C18 must hold)')
    print('wt(D) mean %.2f, share wt<=5: %.5f' % (sum(wts) / len(wts), sum(1 for w in wts if w <= 5) / len(wts)))
