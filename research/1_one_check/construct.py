"""Prototype of the single-check N29 construction (validation only)."""
import random, struct, sys
# (unused path setup removed)
MASK = 0xFFFFFFFF
S = (7,12,17,22)*4 + (5,9,14,20)*4
K = [0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,0xA8304613,0xFD469501,
     0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,0xA679438E,0x49B40821,
     0xF61E2562,0xC040B340,0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,0xD8A1E681,0xE7D3FBC8,
     0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905]
def rotl(x, s): x &= MASK; return ((x << s) | (x >> (32 - s))) & MASK
def rotr(x, s): x &= MASK; return ((x >> s) | (x << (32 - s))) & MASK
def F(x, y, z): return ((x & y) | (~x & z)) & MASK
def G(x, y, z): return ((z & x) | (~z & y)) & MASK
def fn(t, x, y, z): return F(x, y, z) if t < 16 else G(x, y, z)
def gidx(i): return i if i < 16 else (5*i+1) % 16
IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)

def W(Q, t):  # message word implied by window t
    return (rotr(Q[t] - Q[t-1], S[t]) - Q[t-4] - fn(t, Q[t-1], Q[t-2], Q[t-3]) - K[t]) & MASK
def fwd(Q, t, w):  # compute Q[t]
    return (Q[t-1] + rotl(Q[t-4] + fn(t, Q[t-1], Q[t-2], Q[t-3]) + K[t] + w, S[t])) & MASK
def bwd(Q, t, w):  # compute Q[t-4] (a-position)
    return (rotr(Q[t] - Q[t-1], S[t]) - fn(t, Q[t-1], Q[t-2], Q[t-3]) - K[t] - w) & MASK

def Wabs(Q, t, unknown):
    """W(Q,t) where Q[unknown] must be absorbed: evaluate with two placeholders, assert equal."""
    vals = []
    for ph in (0, MASK, 0x5A5A5A5A):
        Q[unknown] = ph; vals.append(W(Q, t))
    del Q[unknown]
    assert len(set(vals)) == 1, (t, unknown)
    return vals[0]

def construct(T, free):
    """T = (A,B,C,D) target words; free = dict of 8 free words. Returns Q dict, check value pair."""
    A, B, C, D = T
    Q = {-4: IV[0], -1: IV[1], -2: IV[2], -3: IV[3], 25: A, 26: D, 27: C, 28: B}
    Q.update(free)
    Q[12] = 0; Q[13] = MASK; Q[16] = Q[15]; Q[20] = MASK; Q[23] = Q[22]
    Q[0] = fwd(Q, 0, W(Q, 19))           # C19 -> Q0
    Q[1] = fwd(Q, 1, Wabs(Q, 16, 14))           # C16 -> Q1  (W16 independent of Q14)
    Q[3] = fwd(Q, 3, W(Q, 26))           # C26 -> Q3
    Q[4] = fwd(Q, 4, Wabs(Q, 23, 21))           # C23 -> Q4  (W23 independent of Q21)
    Q[5] = fwd(Q, 5, W(Q, 20))           # C20 -> Q5
    Q[6] = fwd(Q, 6, Wabs(Q, 17, 14))           # C17 -> Q6  (W17 independent of Q14)
    Q[8] = fwd(Q, 8, W(Q, 27))           # C27 -> Q8
    Q[9] = fwd(Q, 9, Wabs(Q, 24, 21))           # C24 -> Q9  (W24 independent of Q21)
    # C28 -> Q10: R1 step 13 with Q12=0 => F=Q10 (z-position, linear)
    m13 = W(Q, 28)
    Q[10] = (rotr(Q[13] - Q[12], S[13]) - Q[9] - K[13] - m13) & MASK
    Q[21] = fwd(Q, 21, W(Q, 10))         # C21 -> Q21
    # C25 -> Q14: R1 step 14 forward; F(Q13=-1,Q12=0,Q11)=0 independent of Q11
    w25 = (rotr(Q[25] - Q[24], S[25]) - Q[21] - G(Q[24], Q[23], Q[22]) - K[25]) & MASK
    Q[14] = (Q[13] + rotl(Q[10] + F(Q[13], Q[12], 0) + K[14] + w25, S[14])) & MASK
    Q[11] = bwd(Q, 15, W(Q, 22))         # C22 -> Q11 (a-position of R1 step 15)
    w18 = W(Q, 18); m11 = W(Q, 11)
    return Q, w18, m11

def block_from_Q(Q):
    return [W(Q, j) for j in range(16)]

def forward_run(M, steps, override=None):
    Q = {-4: IV[0], -1: IV[1], -2: IV[2], -3: IV[3]}
    for t in range(steps):
        w = M[gidx(t)]
        if override and t in override: w = override[t]
        Q[t] = fwd(Q, t, w)
    return Q

if __name__ == '__main__':
    T = (0x40ae9f56, 0x7e4464d7, 0x21a7ad70, 0x701aafc2)
    rng = random.Random(1)
    ok = 0
    for trial in range(2000):
        free = {k: rng.getrandbits(32) for k in (2, 7, 15, 17, 18, 19, 22, 24)}
        Q, w18, m11 = construct(T, free)
        M = block_from_Q(Q)
        # all constraints except C18 must hold:
        cons = {i: (W(Q, i) == M[gidx(i)]) for i in range(16, 29)}
        bad = [i for i, v in cons.items() if not v and i != 18]
        # relaxed forward: step 18 uses w18 instead of M11
        Qf = forward_run(M, 29, override={18: w18})
        reach = (Qf[25], Qf[28], Qf[27], Qf[26]) == T
        same = all(Qf[t] == Q[t] for t in range(29))
        if not bad and reach and same: ok += 1
        elif trial < 3: print('FAIL', trial, bad, reach, same)
    print('construction valid in', ok, 'of 2000 trials')
