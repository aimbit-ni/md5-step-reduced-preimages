#!/usr/bin/env python3
"""Numerical check of the simplified N34 F1 window formulas (2026-09-24, Discovery). F1 bindings:
Q12=Q13=Q19=Q20=Q22=Q23=Q25=Q26=~0, Q16=Q15, Q28=Q29=Q30=T30 (TF), targets Q30..Q33 = E138 n28-t00 as 34-step state.
Every window w_t (general formula) is compared with the hand-simplified expression used for the F1 solving order."""
import math, random
M = 0xFFFFFFFF
K = [int(abs(math.sin(i + 1)) * 2**32) & M for i in range(64)]
S = [7, 12, 17, 22] * 4 + [5, 9, 14, 20] * 4 + [4, 11, 16, 23] * 4 + [6, 10, 15, 21] * 4
rl = lambda x, c: ((x << c) | (x >> (32 - c))) & M
rr = lambda x, c: ((x >> c) | (x << (32 - c))) & M
F = lambda x, y, z: ((x & y) | (~x & z)) & M
G = lambda x, y, z: ((x & z) | (y & ~z)) & M
H = lambda x, y, z: x ^ y ^ z
T30, T31, T32, T33 = 0x40ae9f56, 0x701aafc2, 0x21a7ad70, 0x7e4464d7
def w(Q, t):
    f = [F, G, H][t // 16]
    return (rr((Q[t] - Q[t - 1]) & M, S[t]) - Q[t - 4] - f(Q[t - 1], Q[t - 2], Q[t - 3]) - K[t]) & M
rnd = random.Random(34)
bad = 0
for trial in range(20000):
    Q = {-4: 0x67452301, -1: 0xEFCDAB89, -2: 0x98BADCFE, -3: 0x10325476}
    for r in range(0, 30):
        Q[r] = rnd.getrandbits(32)
    Q[30], Q[31], Q[32], Q[33] = T30, T31, T32, T33
    for r in (12, 13, 19, 20, 22, 23, 25, 26):
        Q[r] = M
    Q[16] = Q[15]; Q[28] = Q[29] = T30
    exp = {
        12: (rr((~Q[11]) & M, 7) - Q[8] - F(Q[11], Q[10], Q[9]) - K[12]) & M,
        13: (-Q[9] - Q[11] - K[13]) & M,
        14: (rr((Q[14] + 1) & M, 17) - Q[10] + 1 - K[14]) & M,
        15: (rr((Q[15] - Q[14]) & M, 22) - Q[11] + 1 - K[15]) & M,
        16: (1 - Q[15] - K[16]) & M,
        17: (rr((Q[17] - Q[15]) & M, 9) + 1 - Q[15] - K[17]) & M,
        18: (rr((Q[18] - Q[17]) & M, 14) - Q[14] - (Q[17] & Q[15]) - K[18]) & M,
        19: (rr((~Q[18]) & M, 20) - Q[15] - G(Q[18], Q[17], Q[15]) - K[19]) & M,
        20: (-Q[15] - (Q[17] | Q[18]) - K[20]) & M,
        21: (rr((Q[21] + 1) & M, 9) - Q[17] + 1 - K[21]) & M,
        22: (rr((~Q[21]) & M, 14) - Q[18] - Q[21] - K[22]) & M,
        23: (2 - K[23]) & M,
        24: (rr((Q[24] + 1) & M, 5) + 2 - K[24]) & M,
        25: (rr((~Q[24]) & M, 9) - Q[21] - Q[24] - K[25]) & M,
        26: (2 - K[26]) & M,
        27: (rr((Q[27] + 1) & M, 20) + 2 - K[27]) & M,
        28: (rr((T30 - Q[27]) & M, 5) - Q[24] - Q[27] - K[28]) & M,
        29: (1 - T30 - K[29]) & M,
        30: (1 - T30 - K[30]) & M,
        31: (rr((T31 - T30) & M, 20) - Q[27] - T30 - K[31]) & M,
        32: (rr((T32 - T31) & M, 4) - T30 - T31 - K[32]) & M,
        33: (rr((T33 - T32) & M, 11) - T30 - H(T32, T31, T30) - K[33]) & M,
    }
    for t, v in exp.items():
        if w(Q, t) != v:
            bad += 1
            if bad <= 10:
                print(f"mismatch t={t}: general {w(Q, t):08x} simplified {v:08x}")
print(f"checked {len(exp)} windows x 20000 random register sets: {bad} mismatches")
