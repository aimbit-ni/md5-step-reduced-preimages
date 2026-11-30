// n30pad: last block of a PADDED 30-step MD5 preimage (Discovery, 2026-09-23).
// Hash: standard MD5 padding, standard IV, every compression truncated to steps 0..29, feed-forward.
// Last block (L = 64*nb + 55 bytes): M14 = 8L, M15 = 0, byte 55 = 0x80; CV chosen so that the
// construction's constant M13 = w28 has top byte 0x80 (first block IV -> CV found separately).
// Bindings Q5=0, Q9=0, Q10=~0, Q16=~0, Q18=0, Q19=~0, Q22=~0, Q25=Q24 (found by code/pad.c + ranking).
// Constants: Q21 (W22: ROTR(~Q21,14) - Q21 = K22, 4 solutions), Q24 (W25), M13 = w28, W26, W29.
// Outer Q11,Q12 -> Q13 (C28), Q14 (M14), Q15 (M15), Q0 (C19), Q1 (C16), Q2 (C29), Q3 (C26);
//   table for h20(Q4) = ROTR(-Q4,12) - F(Q4,Q3,Q2) (fixed during the inner loop).
// Inner Q6 -> Q17 (C17), Q7 (C18), Q20 (C21), Q4 (C20 via table), Q23 (C23), Q8 (C27); check C24.
// Usage: n30pad H_hex32 L_bytes Q21_hex seed outer_begin outer_end [threads] [nearbits] [innerlog2]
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
static uint64_t splitmix64(uint64_t *s) { uint64_t z = (*s += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
static uint32_t rd32le(const char *hex) { unsigned b[4]; for (int i = 0; i < 4; i++) sscanf(hex + 2 * i, "%2x", &b[i]);
  return b[0] | (b[1] << 8) | (b[2] << 16) | ((uint32_t)b[3] << 24); }

#define TB 28                       /* table buckets: top 28 bits of h20 */
static uint32_t *tab_start;         /* 2^28 bucket starts (entry index, mod 2^32) */
static uint32_t *tab_ent;           /* 2^32 entries: Q4 values grouped by bucket */
static inline uint32_t h20(uint32_t q4, uint32_t Q3, uint32_t Q2) { return rotr(0u - q4, 12) - F(q4, Q3, Q2); }
static void build_table(uint32_t Q3, uint32_t Q2) {
  const uint64_t NB = 1ull << TB;
  memset(tab_start, 0, NB * sizeof(uint32_t));
  #pragma omp parallel for schedule(static)
  for (int64_t q = 0; q < (1ll << 32); q++) {
    uint32_t b = h20((uint32_t)q, Q3, Q2) >> (32 - TB);
    __atomic_fetch_add(&tab_start[b], 1u, __ATOMIC_RELAXED);
  }
  uint32_t acc = 0;                  /* exclusive prefix sum, wraps only at the very end (total 2^32) */
  for (uint64_t b = 0; b < NB; b++) { uint32_t c = tab_start[b]; tab_start[b] = acc; acc += c; }
  uint32_t *cur = malloc(NB * sizeof(uint32_t)); memcpy(cur, tab_start, NB * sizeof(uint32_t));
  #pragma omp parallel for schedule(static)
  for (int64_t q = 0; q < (1ll << 32); q++) {
    uint32_t b = h20((uint32_t)q, Q3, Q2) >> (32 - TB);
    uint32_t pos = __atomic_fetch_add(&cur[b], 1u, __ATOMIC_RELAXED);
    tab_ent[pos] = (uint32_t)q;
  }
  free(cur);
}
static inline uint64_t bucket_end(uint32_t b) { return (b + 1 == (1u << TB)) ? (1ull << 32) : (uint64_t)tab_start[b + 1]; }

typedef struct { uint32_t Qm4, Qm3, Qm2, Qm1, T26, T27, T28, T29, c14, Q21, Q24, w26, w28, w29; } consts_t;
static void setup(consts_t *c, const uint32_t cv[4], const uint32_t st[4], uint32_t c14, uint32_t Q21) {
  c->Qm4 = cv[0]; c->Qm3 = cv[3]; c->Qm2 = cv[2]; c->Qm1 = cv[1];
  c->T26 = st[0]; c->T27 = st[3]; c->T28 = st[2]; c->T29 = st[1]; c->c14 = c14; c->Q21 = Q21;
  c->Q24 = 0u - K[25] - c14 - Q21;
  c->w26 = rotr(c->T26 - c->Q24, 14) + 1 - c->Q24 - K[26];
  c->w28 = rotr(c->T28 - c->T27, 5) - c->Q24 - G(c->T27, c->T26, c->Q24) - K[28];
  c->w29 = rotr(c->T29 - c->T28, 9) - c->Q24 - G(c->T28, c->T27, c->T26) - K[29];
}
static void emit(const char *tag, const consts_t *c, long o, uint32_t r, const uint32_t Q[16], const uint32_t cv[4]) {
  uint32_t q[20]; q[0] = c->Qm4; q[1] = c->Qm3; q[2] = c->Qm2; q[3] = c->Qm1; for (int i = 0; i < 16; i++) q[i + 4] = Q[i];
  unsigned char blk[64];
  for (int j = 0; j < 16; j++) {
    uint32_t m = rotr(q[j + 4] - q[j + 3], S1[j]) - q[j] - F(q[j + 3], q[j + 2], q[j + 1]) - K[j];
    blk[4 * j] = m; blk[4 * j + 1] = m >> 8; blk[4 * j + 2] = m >> 16; blk[4 * j + 3] = m >> 24;
  }
  #pragma omp critical
  { printf("%s outer=%ld r24=%08x cv=%08x%08x%08x%08x block=", tag, o, r, cv[0], cv[1], cv[2], cv[3]);
    for (int j = 0; j < 64; j++) printf("%02x", blk[j]);
    printf("\n"); fflush(stdout); }
}
int main(int argc, char **argv) {
  if (argc < 7) { fprintf(stderr, "usage: H_hex L Q21_hex seed ob oe [threads] [nearbits] [innerlog2]\n"); return 2; }
  uint32_t H[4]; for (int i = 0; i < 4; i++) H[i] = rd32le(argv[1] + 8 * i);
  long L = atol(argv[2]); uint32_t Q21 = (uint32_t)strtoul(argv[3], 0, 16);
  uint64_t seed = strtoull(argv[4], 0, 10); long ob = atol(argv[5]), oe = atol(argv[6]);
  if (argc > 7) omp_set_num_threads(atoi(argv[7]));
  int nearbits = argc > 8 ? atoi(argv[8]) : 32; int ilog = argc > 9 ? atoi(argv[9]) : 32;
  uint32_t nearmask = nearbits >= 32 ? 0xFFFFFFFFu : ((1u << nearbits) - 1);
  if ((uint32_t)(rotr(~Q21, 14) - Q21 - K[22]) != 0) { fprintf(stderr, "Q21 does not solve W22\n"); return 3; }
  uint32_t c14 = (uint32_t)(8 * L);
  uint64_t cs = seed ^ 0xC0FFEE1234567ull; uint32_t cv[4], st[4]; consts_t c; long ncv = 0;
  for (;;) { for (int i = 0; i < 4; i++) cv[i] = (uint32_t)splitmix64(&cs); ncv++;
    for (int i = 0; i < 4; i++) st[i] = H[i] - cv[i];
    setup(&c, cv, st, c14, Q21); if ((c.w28 >> 24) == 0x80) break; }
  printf("CV %08x %08x %08x %08x (A,B,C,D) after %ld draws; state(before FF) %08x %08x %08x %08x; w28=%08x\n",
         cv[0], cv[1], cv[2], cv[3], ncv, st[0], st[1], st[2], st[3], c.w28);
  printf("CONST Q21=%08x Q24=%08x c14=%08x w26=%08x w29=%08x\n", c.Q21, c.Q24, c.c14, c.w26, c.w29); fflush(stdout);
  tab_start = malloc((1ull << TB) * sizeof(uint32_t)); tab_ent = malloc((1ull << 32) * sizeof(uint32_t));
  if (!tab_start || !tab_ent) { fprintf(stderr, "alloc failed\n"); return 4; }
  const int64_t ni = 1ll << ilog;
  uint64_t os = seed * 0x100000001B3ull ^ 0x30A11ull;
  const uint32_t A = c.Qm4, B = c.Qm1, C = c.Qm2, D = c.Qm3;
  for (long o = 0; o < oe; o++) {
    uint64_t r1 = splitmix64(&os);
    if (o < ob) continue;
    uint32_t Q11 = (uint32_t)r1, Q12 = (uint32_t)(r1 >> 32);
    uint32_t Q13 = Q12 + rotl(c.w28 + K[13] + (Q11 | ~Q12), 12);
    uint32_t Q14 = Q13 + rotl(c14 + K[14] - 1 + F(Q13, Q12, Q11), 17);
    uint32_t Q15 = Q14 + rotl(Q11 + F(Q14, Q13, Q12) + K[15], 22);
    uint32_t W19 = ~Q15 - K[19];
    uint32_t Q0 = B + rotl(W19 + A + F(B, C, D) + K[0], 7);
    uint32_t W16 = rotr(~Q15, 5) - Q12 - G(Q15, Q14, Q13) - K[16];
    uint32_t Q1 = Q0 + rotl(W16 + D + F(Q0, B, C) + K[1], 12);
    uint32_t Q2 = Q1 + rotl(c.w29 + C + F(Q1, Q0, B) + K[2], 17);
    uint32_t Q3 = Q2 + rotl(c.w26 + B + F(Q2, Q1, Q0) + K[3], 22);
    double t0 = omp_get_wtime();
    build_table(Q3, Q2);
    double t1 = omp_get_wtime();
    const uint32_t c17 = Q13 + (Q14 | Q15) + K[17];
    const uint32_t q11r = rotr(Q11 + 1, 22) - K[11];
    const uint32_t F321 = F(Q3, Q2, Q1);
    const uint32_t w27c = rotr(c.T27 - c.T26, 20) - (c.T26 & c.Q24) - K[27];
    const uint32_t Q24 = c.Q24;
    uint64_t hits = 0, part16 = 0, cands = 0;
    #pragma omp parallel for schedule(dynamic, 1 << 16) reduction(+:hits,part16,cands)
    for (int64_t ii = 0; ii < ni; ii++) {
      uint32_t Q6 = (uint32_t)ii;
      uint32_t M6 = rotr(Q6, 17) - Q2 - Q3 - K[6];
      uint32_t Q17 = rotl(M6 + c17, 9) - 1;
      uint32_t W18 = rotr(0u - Q17, 14) - Q14 - (Q17 | ~Q15) - K[18];
      uint32_t Q7 = q11r - W18;
      uint32_t M10 = 0xFFFFFFFFu - Q6 - Q7 - K[10];
      uint32_t Q20 = Q21 - rotl(M10 + Q17 - 1 + K[21], 9);
      uint32_t W20 = rotr(Q20 + 1, 5) + 1 - Q17 - K[20];
      uint32_t want = W20 + Q1 + K[5];
      uint32_t b = want >> (32 - TB);
      uint64_t e0 = tab_start[b], e1 = bucket_end(b);
      for (uint64_t e = e0; e < e1; e++) {
        uint32_t Q4 = tab_ent[e];
        if (h20(Q4, Q3, Q2) != want) continue;
        uint32_t M4 = rotr(Q4 - Q3, 7) - Q0 - F321 - K[4];
        uint32_t Q23 = rotl(M4 - 1 + (Q20 | Q21) + K[23], 20) - 1;
        uint32_t W27 = w27c - Q23;
        uint32_t Q8 = Q7 + rotl(W27 + Q4 + (Q7 & Q6) + K[8], 7);
        uint32_t W24 = rotr(Q24 - Q23, 5) - Q20 - (Q23 | ~Q21) - K[24];
        uint32_t M9 = rotr(0u - Q8, 12) - F(Q8, Q7, Q6) - K[9];
        uint32_t r = W24 ^ M9; cands++;
        if ((r & 0xFFFF) == 0) { part16++;
          if ((r & nearmask) == 0) { if (r == 0) hits++;
            uint32_t Q[16] = {Q0, Q1, Q2, Q3, Q4, 0, Q6, Q7, Q8, 0, 0xFFFFFFFFu, Q11, Q12, Q13, Q14, Q15};
            emit(r == 0 ? "HIT" : "NEAR", &c, o, r, Q, cv); } }
      }
    }
    double t2 = omp_get_wtime();
    printf("OUTER %ld done: table %.1fs inner %.1fs inner=2^%d candidates=%lu hits=%lu low16=%lu\n",
           o, t1 - t0, t2 - t1, ilog, cands, hits, part16); fflush(stdout);
  }
  return 0;
}
