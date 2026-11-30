// n29pad: last block of a PADDED 29-step MD5 preimage (Discovery, 2026-09-23).
// Hash definition (checked by the independent md5_reduced_padded.py): standard MD5 padding, standard IV,
// every compression truncated to steps 0..28, feed-forward after each block.
// This program builds the LAST block (bytes 0..54 data, byte 55 = 0x80, M14 = 8*L, M15 = 0) for a
// chaining value CV chosen here so that the construction's fixed M13 = w28 has top byte 0x80, and prints
// CV plus the block; the first block (IV -> CV) is found separately with the unchanged E277 tool.
// Construction (algebra self-tested in n29pad_proto.py, 300/300):
//   bindings Q1=Q0, Q3=Q2, Q5=0, Q9=0, Q10=~0, Q19=~0, Q22=~0, Q24=T25; constants Q21 (W25=c14),
//   Q18 (W22=0), Q0 (C26), M13=w28; outer Q11,Q12 (+free Q17 bits) with condition (Q18^gv)&Q16 == 0;
//   inner Q20 -> Q6 (C21), Q2 (C17, 2*Q2=d), Q4 (C20), Q23 (C23), Q8 (C27); check C24 (32 bit).
// Usage: n29pad H_hex32 L_bytes seed outer_begin outer_end [threads] [nearbits] [innerlog2]
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
static inline uint32_t rotl(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
#define F(x, y, z) (((x) & (y)) | (~(x) & (z)))
#define G(x, y, z) (((x) & (z)) | ((y) & ~(z)))
static const uint32_t K[32] = {0xD76AA478, 0xE8C7B756, 0x242070DB, 0xC1BDCEEE, 0xF57C0FAF, 0x4787C62A,
 0xA8304613, 0xFD469501, 0x698098D8, 0x8B44F7AF, 0xFFFF5BB1, 0x895CD7BE, 0x6B901122, 0xFD987193,
 0xA679438E, 0x49B40821, 0xF61E2562, 0xC040B340, 0x265E5A51, 0xE9B6C7AA, 0xD62F105D, 0x02441453,
 0xD8A1E681, 0xE7D3FBC8, 0x21E1CDE6, 0xC33707D6, 0xF4D50D87, 0x455A14ED, 0xA9E3E905, 0xFCEFA3F8,
 0x676F02D9, 0x8D2A4C8A};
static const int S1[16] = {7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22};
static const uint32_t IVW[4] = {0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u};
static uint64_t splitmix64(uint64_t *s) { uint64_t z = (*s += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
static uint32_t rd32le(const char *hex) { unsigned b[4]; for (int i = 0; i < 4; i++) sscanf(hex + 2 * i, "%2x", &b[i]);
  return b[0] | (b[1] << 8) | (b[2] << 16) | ((uint32_t)b[3] << 24); }

typedef struct { uint32_t Qm4, Qm3, Qm2, Qm1, T25, T26, T27, T28, c14, Q21, Q18, w26, Q0, w28, M0, M1; } consts_t;

static void setup(consts_t *c, const uint32_t cv[4], const uint32_t st[4], uint32_t c14) {
  c->Qm4 = cv[0]; c->Qm3 = cv[3]; c->Qm2 = cv[2]; c->Qm1 = cv[1];
  c->T25 = st[0]; c->T26 = st[3]; c->T27 = st[2]; c->T28 = st[1]; c->c14 = c14;
  c->Q21 = 0u - c->T25 - K[25] - c14;
  c->Q18 = rotr(~c->Q21, 14) - c->Q21 - K[22];
  c->w26 = rotr(c->T26 - c->T25, 14) + 1 - c->T25 - K[26];
  c->Q0 = 0u - c->Qm1 - K[3] - c->w26;
  c->w28 = rotr(c->T28 - c->T27, 5) - c->T25 - G(c->T27, c->T26, c->T25) - K[28];
  c->M0 = rotr(c->Q0 - c->Qm1, 7) - c->Qm4 - F(c->Qm1, c->Qm2, c->Qm3) - K[0];
  c->M1 = 0u - c->Qm3 - F(c->Q0, c->Qm1, c->Qm2) - K[1];
}
static void emit(const char *tag, const consts_t *c, long o, uint32_t r24, const uint32_t Q[16], const uint32_t cv[4]) {
  uint32_t q[20]; q[0] = c->Qm4; q[1] = c->Qm3; q[2] = c->Qm2; q[3] = c->Qm1; for (int i = 0; i < 16; i++) q[i + 4] = Q[i];
  unsigned char blk[64];
  for (int j = 0; j < 16; j++) {
    uint32_t m = rotr(q[j + 4] - q[j + 3], S1[j]) - q[j] - F(q[j + 3], q[j + 2], q[j + 1]) - K[j];
    blk[4 * j] = m; blk[4 * j + 1] = m >> 8; blk[4 * j + 2] = m >> 16; blk[4 * j + 3] = m >> 24; }
  #pragma omp critical
  { printf("%s outer=%ld r24=%08x cv=%08x%08x%08x%08x block=", tag, o, r24, cv[0], cv[1], cv[2], cv[3]);
    for (int j = 0; j < 64; j++) printf("%02x", blk[j]); printf("\n"); fflush(stdout); }
}
int main(int argc, char **argv) {
  if (argc < 6) { fprintf(stderr, "usage: H_hex L seed ob oe [threads] [nearbits] [innerlog2]\n"); return 2; }
  uint32_t H[4]; for (int i = 0; i < 4; i++) H[i] = rd32le(argv[1] + 8 * i);
  long L = atol(argv[2]); uint64_t seed = strtoull(argv[3], 0, 10); long ob = atol(argv[4]), oe = atol(argv[5]);
  if (argc > 6) omp_set_num_threads(atoi(argv[6]));
  int nearbits = argc > 7 ? atoi(argv[7]) : 32; int ilog = argc > 8 ? atoi(argv[8]) : 32;
  uint32_t nearmask = nearbits >= 32 ? 0xFFFFFFFFu : ((1u << nearbits) - 1);
  uint32_t c14 = (uint32_t)(8 * L);
  // choose CV: first seeded candidate with top byte of w28 = 0x80
  uint64_t cs = seed ^ 0xC0FFEE1234567ull; uint32_t cv[4], st[4]; consts_t c; long ncv = 0;
  for (;;) { for (int i = 0; i < 4; i++) cv[i] = (uint32_t)splitmix64(&cs); ncv++;
    for (int i = 0; i < 4; i++) st[i] = H[i] - cv[i];
    setup(&c, cv, st, c14); if ((c.w28 >> 24) == 0x80) break; }
  printf("CV %08x %08x %08x %08x (A,B,C,D) after %ld draws; state(before FF) %08x %08x %08x %08x; w28=%08x\n",
         cv[0], cv[1], cv[2], cv[3], ncv, st[0], st[1], st[2], st[3], c.w28);
  printf("CONST Q0=%08x Q18=%08x Q21=%08x c14=%08x\n", c.Q0, c.Q18, c.Q21, c.c14); fflush(stdout);
  const int64_t ni = 1ll << ilog;
  uint64_t os = seed * 0x100000001B3ull ^ 0x29A11ull; long o = 0, tried_outer = 0;
  for (long used = 0; used < oe; ) {
    uint64_t r1 = splitmix64(&os), r2 = splitmix64(&os); tried_outer++;
    uint32_t Q11 = (uint32_t)r1, Q12 = (uint32_t)(r1 >> 32), qf = (uint32_t)r2;
    uint32_t Q13 = Q12 + rotl(c.w28 + K[13] + (Q11 | ~Q12), 12);
    uint32_t Q14 = Q13 + rotl(c.c14 + K[14] - 1 + F(Q13, Q12, Q11), 17);
    uint32_t Q15 = Q14 + rotl(Q11 + F(Q14, Q13, Q12) + K[15], 22);
    uint32_t Q16 = Q15 + rotl(c.M1 + Q12 + G(Q15, Q14, Q13) + K[16], 5);
    uint32_t gv = rotr(~c.Q18, 20) - Q15 - K[19] - c.M0;
    if ((c.Q18 ^ gv) & Q16) continue;                 // C19 condition (outer, cheap)
    o = used++; if (o < ob) continue;
    uint32_t Q17 = (gv & ~Q16) | (qf & Q16);
    uint32_t W18 = rotr(c.Q18 - Q17, 14) - Q14 - G(Q17, Q16, Q15) - K[18];
    uint32_t Q7 = rotr(Q11 + 1, 22) - K[11] - W18;
    uint32_t W17 = rotr(Q17 - Q16, 9) - Q13 - G(Q16, Q15, Q14) - K[17];
    const uint32_t Q21 = c.Q21, Q18 = c.Q18, Q0 = c.Q0, T25 = c.T25, T26 = c.T26, T27 = c.T27;
    const uint32_t w21c = Q17 + K[21], w20c = Q16 + (Q17 | Q18) + K[20];
    const uint32_t w27c = rotr(T27 - T26, 20) - (T26 & T25) - K[27];
    uint64_t hits = 0, part16 = 0, cands = 0;
    #pragma omp parallel for schedule(static) reduction(+:hits,part16,cands)
    for (int64_t ii = 0; ii < ni; ii++) {
      uint32_t Q20 = (uint32_t)ii;
      uint32_t W21 = rotr(Q21 - Q20, 9) - (Q20 | ~Q18) - w21c;
      uint32_t Q6 = 0xFFFFFFFFu - Q7 - K[10] - W21;
      uint32_t d = rotr(Q6, 17) - K[6] - W17;
      if (d & 1) continue;
      uint32_t W20 = rotr(Q20 + 1, 5) - w20c;
      for (int h = 0; h < 2; h++) {
        uint32_t Q2 = (d >> 1) | (h ? 0x80000000u : 0);
        uint32_t Q4 = 0u - rotl(W20 + Q0 + Q2 + K[5], 12);
        uint32_t M4 = rotr(Q4 - Q2, 7) - Q0 - (Q2 | Q0) - K[4];
        uint32_t Q23 = rotl(M4 - 1 + (Q20 | Q21) + K[23], 20) - 1;
        uint32_t W27 = w27c - Q23;
        uint32_t Q8 = Q7 + rotl(W27 + Q4 + (Q7 & Q6) + K[8], 7);
        uint32_t W24 = rotr(T25 - Q23, 5) - Q20 - (Q23 | ~Q21) - K[24];
        uint32_t M9 = rotr(0u - Q8, 12) - F(Q8, Q7, Q6) - K[9];
        uint32_t r = W24 ^ M9; cands++;
        if ((r & 0xFFFF) == 0) { part16++;
          if ((r & nearmask) == 0) { if (r == 0) hits++;
            uint32_t Q[16] = {Q0, Q0, Q2, Q2, Q4, 0, Q6, Q7, Q8, 0, 0xFFFFFFFFu, Q11, Q12, Q13, Q14, Q15};
            emit(r == 0 ? "HIT" : "NEAR", &c, o, r, Q, cv); } }
      }
    }
    printf("OUTER %ld done (outer draws %ld): inner=2^%d candidates=%lu hits=%lu low16=%lu (expect cand/2^16)\n",
           o, tried_outer, ilog, cands, hits, part16); fflush(stdout);
  }
  return 0;
}
