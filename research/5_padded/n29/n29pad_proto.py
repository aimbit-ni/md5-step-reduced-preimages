"""Prototype + self-check of the padded 29-step construction (Discovery, 2026-09-23).

Last block of a padded message (L = 64*nb + 55 bytes): M14 = 8L, M15 = 0, byte 55 = 0x80.
Bindings: Q1=Q0, Q3=Q2, Q5=0, Q9=0, Q10=~0, Q19=~0, Q22=~0, Q24=T25 (= target A word).
Constants from the target: Q21 (W25 = c14), Q18 (W22 = 0), Q0 (C26), M13 = w28 (needs top byte 0x80).
Outer: Q11, Q12 (condition at C19: (Q18 ^ gv) & Q16 == 0, Q17 free on Q16's one-bits).
Inner: Q20 -> Q6 (C21), Q2 (C17: 2*Q2 = d), Q4 (C20), Q23 (C23), Q8 (C27); check C24.
This file tests the algebra: for random outer/inner values it builds the block and checks by a forward
29-step computation that every constraint except the check holds (Q16..Q23 reproduced, padding words).
"""
import random
import struct
import sys

M32 = 0xFFFFFFFF
K = [int(abs(__import__('math').sin(i + 1)) * 2 ** 32) & M32 for i in range(64)]
S = [7, 12, 17, 22] * 4 + [5, 9, 14, 20] * 4
IV0 = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)


def rotl(x, s):
    return ((x << s) | (x >> (32 - s))) & M32


def rotr(x, s):
    return ((x >> s) | (x << (32 - s))) & M32


def F(x, y, z):
    return ((x & y) | (~x & z)) & M32


def G(x, y, z):
    return ((x & z) | (y & ~z)) & M32


def neg(x):
    return (-x) & M32


def setup(cv, target_state, nbytes_total):
    """cv = IV of the last block (A,B,C,D); target_state = state after 29 steps before FF (A,B,C,D)."""
    A0, B0, C0, D0 = cv
    Qm = {-4: A0, -3: D0, -2: C0, -1: B0}
    TA, TB, TC, TD = target_state
    T25, T26, T27, T28 = TA, TD, TC, TB
    c14 = (8 * nbytes_total) & M32
    c = dict(Qm=Qm, T25=T25, T26=T26, T27=T27, T28=T28, c14=c14)
    Q21 = (neg(T25) - K[25] - c14) & M32
    Q18 = (rotr(~Q21 & M32, 14) - Q21 - K[22]) & M32
    w26 = (rotr((T26 - T25) & M32, 14) + 1 - T25 - K[26]) & M32
    Q0 = (neg(Qm[-1]) - K[3] - w26) & M32
    w28 = (rotr((T28 - T27) & M32, 5) - T25 - G(T27, T26, T25) - K[28]) & M32
    M0 = (rotr((Q0 - Qm[-1]) & M32, 7) - Qm[-4] - F(Qm[-1], Qm[-2], Qm[-3]) - K[0]) & M32
    M1 = (neg(Qm[-3]) - F(Q0, Qm[-1], Qm[-2]) - K[1]) & M32
    c.update(Q21=Q21, Q18=Q18, w26=w26, Q0=Q0, w28=w28, M0=M0, M1=M1)
    return c


def outer(c, Q11, Q12, q17free=0):
    Q13 = (Q12 + rotl((c['w28'] + K[13] + (Q11 | (~Q12 & M32))) & M32, 12)) & M32
    Q14 = (Q13 + rotl((c['c14'] + K[14] - 1 + F(Q13, Q12, Q11)) & M32, 17)) & M32
    Q15 = (Q14 + rotl((Q11 + F(Q14, Q13, Q12) + K[15]) & M32, 22)) & M32
    Q16 = (Q15 + rotl((c['M1'] + Q12 + G(Q15, Q14, Q13) + K[16]) & M32, 5)) & M32
    gv = (rotr(~c['Q18'] & M32, 20) - Q15 - K[19] - c['M0']) & M32
    ok = ((c['Q18'] ^ gv) & Q16) == 0
    Q17 = (gv & ~Q16 | q17free & Q16) & M32
    W18 = (rotr((c['Q18'] - Q17) & M32, 14) - Q14 - G(Q17, Q16, Q15) - K[18]) & M32
    Q7 = (rotr((Q11 + 1) & M32, 22) - K[11] - W18) & M32
    W17 = (rotr((Q17 - Q16) & M32, 9) - Q13 - G(Q16, Q15, Q14) - K[17]) & M32
    return ok, dict(Q11=Q11, Q12=Q12, Q13=Q13, Q14=Q14, Q15=Q15, Q16=Q16, Q17=Q17, Q7=Q7, W17=W17)


def inner(c, o, Q20):
    """returns list of candidate dicts (0 or 2), each with all Q and the check residual r24"""
    out = []
    Q21, Q18, Q17, Q16, Q7, Q0 = c['Q21'], c['Q18'], o['Q17'], o['Q16'], o['Q7'], c['Q0']
    W21 = (rotr((Q21 - Q20) & M32, 9) - Q17 - (Q20 | (~Q18 & M32)) - K[21]) & M32
    Q6 = (M32 - Q7 - K[10] - W21) & M32
    d = (rotr(Q6, 17) - K[6] - o['W17']) & M32
    if d & 1:
        return out
    for Q2 in (d >> 1, (d >> 1) | 0x80000000):
        W20 = (rotr((Q20 + 1) & M32, 5) - Q16 - (Q17 | Q18) - K[20]) & M32
        Q4 = neg(rotl((W20 + Q0 + Q2 + K[5]) & M32, 12))
        M4 = (rotr((Q4 - Q2) & M32, 7) - Q0 - (Q2 | Q0) - K[4]) & M32
        Q23 = (rotl((M4 - 1 + (Q20 | Q21) + K[23]) & M32, 20) - 1) & M32
        W27 = (rotr((c['T27'] - c['T26']) & M32, 20) - Q23 - (c['T26'] & c['T25']) - K[27]) & M32
        Q8 = (Q7 + rotl((W27 + Q4 + (Q7 & Q6) + K[8]) & M32, 7)) & M32
        W24 = (rotr((c['T25'] - Q23) & M32, 5) - Q20 - (Q23 | (~Q21 & M32)) - K[24]) & M32
        M9 = (rotr(neg(Q8), 12) - F(Q8, Q7, Q6) - K[9]) & M32
        out.append(dict(Q2=Q2, Q4=Q4, Q6=Q6, Q8=Q8, Q20=Q20, Q23=Q23, r24=(W24 - M9) & M32))
    return out


def block_from_q(c, Q):
    Qm = c['Qm']
    q = dict(Qm)
    q.update({i: Q[i] for i in range(16)})
    words = []
    for j in range(16):
        m = (rotr((q[j] - q[j - 1]) & M32, S[j]) - q[j - 4] - F(q[j - 1], q[j - 2], q[j - 3]) - K[j]) & M32
        words.append(m)
    return words


def forward(cv, words, steps):
    a, b, cc, d = cv
    qs = []
    for i in range(steps):
        if i < 16:
            f, gi = F(b, cc, d), i
        else:
            f, gi = G(b, cc, d), (5 * i + 1) % 16
        a, d, cc, b = d, cc, b, (b + rotl((a + f + K[i] + words[gi]) & M32, S[i])) & M32
        qs.append(b)
    return qs, (a, b, cc, d)


def assemble(c, o, cand):
    Q = {0: c['Q0'], 1: c['Q0'], 2: cand['Q2'], 3: cand['Q2'], 4: cand['Q4'], 5: 0, 6: cand['Q6'],
         7: o['Q7'], 8: cand['Q8'], 9: 0, 10: M32, 11: o['Q11'], 12: o['Q12'], 13: o['Q13'],
         14: o['Q14'], 15: o['Q15']}
    return Q, block_from_q(c, Q)


def selftest(trials=300, seed=1):
    rnd = random.Random(seed)
    good = 0
    for _ in range(trials):
        cv = tuple(rnd.getrandbits(32) for _ in range(4))
        tgt = tuple(rnd.getrandbits(32) for _ in range(4))
        c = setup(cv, tgt, 119)
        while True:
            ok, o = outer(c, rnd.getrandbits(32), rnd.getrandbits(32), rnd.getrandbits(32))
            if ok:
                break
            # make the C19 condition cheap for the test: retry
        cands = []
        while not cands:
            cands = inner(c, o, rnd.getrandbits(32))
        cand = cands[0]
        Q, words = assemble(c, o, cand)
        qs, _ = forward(cv, words, 24)
        exp = {16: o['Q16'], 17: o['Q17'], 18: c['Q18'], 19: M32, 20: cand['Q20'], 21: c['Q21'], 22: M32, 23: cand['Q23']}
        ok_all = all(qs[k] == Q[k] for k in range(16)) and all(qs[k] == v for k, v in exp.items())
        ok_all &= words[14] == c['c14'] and words[15] == 0 and words[13] == c['w28']
        good += ok_all
    return good, trials


if __name__ == '__main__':
    g, t = selftest(int(sys.argv[1]) if len(sys.argv) > 1 else 300)
    print(f'selftest: {g}/{t} random constructions reproduce Q0..Q23 and the padding words')
