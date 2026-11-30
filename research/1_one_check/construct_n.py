"""Generic single-check construction for MD5-N in {29,30,31} (validation prototype).
Bindings Q12=0, Q13=~0, Q16=Q15, Q20=~0, Q23=Q22. Target occupies Q[N-4..N-1].
Solve order (all pivots easy): C19->Q0, C16->Q1, [C29->Q2], C26->Q3, C23->Q4, C20->Q5, C17->Q6,
[C30->Q7], C27->Q8, C24->Q9, C28->Q10, C21->Q21, C25->Q14, C22->Q11; residual check C18.
Free: Q15,Q17,Q18,Q19,Q22,Q24 plus N29:{Q2,Q7}, N30:{Q7,Q25}, N31:{Q25,Q26}."""
import random, struct
MASK = 0xFFFFFFFF
S = (7,12,17,22)*4 + (5,9,14,20)*4
K = [0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,0xA8304613,0xFD469501,
     0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,0xA679438E,0x49B40821,
     0xF61E2562,0xC040B340,0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,0xD8A1E681,0xE7D3FBC8,
     0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905,0xFCEFA3F8,0x676F02D9,0x8D2A4C8A]
IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
def rotl(x, s): x &= MASK; return ((x << s) | (x >> (32 - s))) & MASK
def rotr(x, s): x &= MASK; return ((x >> s) | (x << (32 - s))) & MASK
def F(x, y, z): return ((x & y) | (~x & z)) & MASK
def G(x, y, z): return ((z & x) | (~z & y)) & MASK
def fn(t, x, y, z): return F(x, y, z) if t < 16 else G(x, y, z)
def gidx(i): return i if i < 16 else (5*i+1) % 16
def W(Q, t): return (rotr(Q[t] - Q[t-1], S[t]) - Q[t-4] - fn(t, Q[t-1], Q[t-2], Q[t-3]) - K[t]) & MASK
def fwd(Q, t, w): return (Q[t-1] + rotl(Q[t-4] + fn(t, Q[t-1], Q[t-2], Q[t-3]) + K[t] + w, S[t])) & MASK
def bwd(Q, t, w): return (rotr(Q[t] - Q[t-1], S[t]) - fn(t, Q[t-1], Q[t-2], Q[t-3]) - K[t] - w) & MASK
def Wabs(Q, t, unknown):
    vals = []
    for ph in (0, MASK, 0x5A5A5A5A, 0x12345678):
        Q[unknown] = ph; vals.append(W(Q, t))
    del Q[unknown]
    assert len(set(vals)) == 1, (t, unknown)
    return vals[0]
FREE = {29: (2, 7, 15, 17, 18, 19, 22, 24), 30: (7, 15, 17, 18, 19, 22, 24, 25),
        31: (15, 17, 18, 19, 22, 24, 25, 26)}
def target_Q(N, T):
    A, B, C, D = T
    return {N-4: A, N-3: D, N-2: C, N-1: B}
def construct(N, T, free):
    Q = {-4: IV[0], -1: IV[1], -2: IV[2], -3: IV[3]}
    Q.update(target_Q(N, T)); Q.update(free)
    Q[12] = 0; Q[13] = MASK; Q[16] = Q[15]; Q[20] = MASK; Q[23] = Q[22]
    Q[0] = fwd(Q, 0, W(Q, 19))
    Q[1] = fwd(Q, 1, Wabs(Q, 16, 14))
    if N >= 30: Q[2] = fwd(Q, 2, W(Q, 29))
    Q[3] = fwd(Q, 3, W(Q, 26))
    Q[4] = fwd(Q, 4, Wabs(Q, 23, 21))
    Q[5] = fwd(Q, 5, W(Q, 20))
    Q[6] = fwd(Q, 6, Wabs(Q, 17, 14))
    if N >= 31: Q[7] = fwd(Q, 7, W(Q, 30))
    Q[8] = fwd(Q, 8, W(Q, 27))
    Q[9] = fwd(Q, 9, Wabs(Q, 24, 21))
    m13 = W(Q, 28)
    Q[10] = (rotr(Q[13] - Q[12], S[13]) - Q[9] - K[13] - m13) & MASK
    Q[21] = fwd(Q, 21, W(Q, 10))
    w25 = W(Q, 25)
    Q[14] = (Q[13] + rotl(Q[10] + F(Q[13], Q[12], 0) + K[14] + w25, S[14])) & MASK
    Q[11] = bwd(Q, 15, W(Q, 22))
    return Q, W(Q, 18), W(Q, 11)
def block_from_Q(Q): return [W(Q, j) for j in range(16)]
def forward_run(M, steps, override=None):
    Q = {-4: IV[0], -1: IV[1], -2: IV[2], -3: IV[3]}
    for t in range(steps):
        w = override[t] if override and t in override else M[gidx(t)]
        Q[t] = fwd(Q, t, w)
    return Q
def state_of(Q, N): return (Q[N-4], Q[N-1], Q[N-2], Q[N-3])
if __name__ == '__main__':
    T = (0x40ae9f56, 0x7e4464d7, 0x21a7ad70, 0x701aafc2)
    for N in (29, 30, 31):
        rng = random.Random(N); ok = 0
        for trial in range(1000):
            free = {k: rng.getrandbits(32) for k in FREE[N]}
            Q, w18, m11 = construct(N, T, free)
            M = block_from_Q(Q)
            bad = [i for i in range(16, N) if i != 18 and W(Q, i) != M[gidx(i)]]
            Qf = forward_run(M, N, override={18: w18})
            if not bad and state_of(Qf, N) == T and all(Qf[t] == Q[t] for t in range(N)): ok += 1
        print(f'N={N}: construction valid in {ok}/1000 (all reuse equations except C18, relaxed run reaches target)')
