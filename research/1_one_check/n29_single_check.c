// MD5-N29 preimage search via single-check algebraic construction.
// Task: first 29 steps of the MD5 compression function, standard IV, one raw 64-byte block,
// no padding, state (A,B,C,D) before feed-forward.  Q_i = register B after step i.
// Bindings: Q12=0, Q13=~0, Q16=Q15, Q20=~0, Q23=Q22.  Free: Q2,Q7,Q15,Q17,Q18,Q19,Q22,Q24.
// 12 of 13 round-2 word reuses are solved exactly; residual check C18: W18 == M11.
// Usage: n29_single_check A B C D seed outer_begin outer_end [threads] [nearbits] [q7log2]
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static inline uint32_t rotl(uint32_t x, int s){ return (x<<s)|(x>>(32-s)); }
static inline uint32_t rotr(uint32_t x, int s){ return (x>>s)|(x<<(32-s)); }
#define F(x,y,z) (((x)&(y))|(~(x)&(z)))
#define G(x,y,z) (((z)&(x))|(~(z)&(y)))
static const uint32_t K[29]={0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,
 0xA8304613,0xFD469501,0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,
 0xA679438E,0x49B40821,0xF61E2562,0xC040B340,0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,
 0xD8A1E681,0xE7D3FBC8,0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905};
static const int S[16]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22};
#define A0 0x67452301u
#define B0 0xEFCDAB89u
#define C0 0x98BADCFEu
#define D0 0x10325476u

static uint64_t splitmix64(uint64_t *s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull);
  z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }

int main(int argc, char **argv){
  if(argc<8){ fprintf(stderr,"usage: A B C D seed outer_begin outer_end [threads]\n"); return 2; }
  uint32_t TA=strtoul(argv[1],0,16), TB=strtoul(argv[2],0,16), TC=strtoul(argv[3],0,16), TD=strtoul(argv[4],0,16);
  uint64_t seed=strtoull(argv[5],0,10); long ob=atol(argv[6]), oe=atol(argv[7]);
  if(argc>8) omp_set_num_threads(atoi(argv[8]));
  int nearbits = argc>9 ? atoi(argv[9]) : 32; int q7log = argc>10 ? atoi(argv[10]) : 32;
  const uint32_t nearmask = nearbits>=32 ? 0xFFFFFFFFu : ((1u<<nearbits)-1);
  const int64_t q7n = 1ll<<q7log;
  const uint32_t T25=TA, T26=TD, T27=TC, T28=TB;
  for(long o=ob;o<oe;o++){
    uint64_t st=seed*0x100000001B3ull ^ (uint64_t)o*0x9E3779B97F4A7C15ull;
    uint64_t r1=splitmix64(&st), r2=splitmix64(&st), r3=splitmix64(&st), r4=splitmix64(&st);
    const uint32_t Q2=(uint32_t)r1, Q15=(uint32_t)(r1>>32), Q17=(uint32_t)r2, Q18=(uint32_t)(r2>>32),
                   Q19=(uint32_t)r3, Q22=(uint32_t)(r3>>32), Q24=(uint32_t)r4;
    const uint32_t Q12=0, Q13=0xFFFFFFFFu, Q16=Q15, Q20=0xFFFFFFFFu, Q23=Q22;
    // outer (Q7-independent) part
    uint32_t W19=rotr(Q19-Q18,20)-Q15-G(Q18,Q17,Q16)-K[19];
    uint32_t Q0=B0+rotl(A0+F(B0,C0,D0)+K[0]+W19,7);
    uint32_t W16=0u-Q15-K[16];
    uint32_t Q1=Q0+rotl(D0+F(Q0,B0,C0)+K[1]+W16,12);
    uint32_t W26=rotr(T26-T25,14)-Q22-G(T25,Q24,Q23)-K[26];
    uint32_t Q3=Q2+rotl(B0+F(Q2,Q1,Q0)+K[3]+W26,22);
    uint32_t W23=0u-Q19-Q22-K[23];
    uint32_t Q4=Q3+rotl(Q0+F(Q3,Q2,Q1)+K[4]+W23,7);
    uint32_t W20=rotr(Q20-Q19,5)-Q16-G(Q19,Q18,Q17)-K[20];
    uint32_t Q5=Q4+rotl(Q1+F(Q4,Q3,Q2)+K[5]+W20,12);
    uint32_t W17=rotr(Q17-Q16,9)-Q13-Q15-K[17];
    uint32_t Q6=Q5+rotl(Q2+F(Q5,Q4,Q3)+K[6]+W17,17);
    uint32_t W27=rotr(T27-T26,20)-Q23-G(T26,T25,Q24)-K[27];
    uint32_t W24=rotr(Q24-Q23,5)-Q20-Q22-K[24];
    uint32_t W28=rotr(T28-T27,5)-Q24-G(T27,T26,T25)-K[28];
    const uint32_t c10=rotr(Q13-Q12,12)-K[13]-W28;
    const uint32_t g21=Q18|Q19, c25=rotr(T25-Q24,9)-(Q22&Q24)-K[25];
    const uint32_t c18a=rotr(Q18-Q17,14)-(Q15&Q17)-K[18];
    uint64_t hits=0, part16=0;
    #pragma omp parallel for schedule(static) reduction(+:hits,part16)
    for(int64_t q7i=0;q7i<q7n;q7i++){
      uint32_t Q7=(uint32_t)q7i;
      uint32_t Q8=Q7+rotl(Q4+F(Q7,Q6,Q5)+K[8]+W27,7);
      uint32_t Q9=Q8+rotl(Q5+F(Q8,Q7,Q6)+K[9]+W24,12);
      uint32_t Q10=c10-Q9;
      uint32_t M10=rotr(Q10-Q9,17)-Q6-F(Q9,Q8,Q7)-K[10];
      uint32_t Q21=Q20+rotl(Q17+g21+K[21]+M10,9);
      uint32_t W25=c25-Q21;
      uint32_t Q14=Q13+rotl(Q10+K[14]+W25,17);
      uint32_t W22=rotr(Q22-Q21,14)-Q18-((Q19&Q21)|~Q19)-K[22];
      uint32_t Q11=rotr(Q15-Q14,22)-Q14-K[15]-W22;
      uint32_t W18=c18a-Q14;
      uint32_t M11=rotr(Q11-Q10,22)-Q7-F(Q10,Q9,Q8)-K[11];
      uint32_t d=W18^M11;
      if((d&0xFFFF)==0){ part16++;
        if((d&nearmask)==0){
          if(d==0) hits++;
          uint32_t Q[33]; // index i+4
          #define q(i) Q[(i)+4]
          q(-4)=A0; q(-3)=D0; q(-2)=C0; q(-1)=B0;
          q(0)=Q0;q(1)=Q1;q(2)=Q2;q(3)=Q3;q(4)=Q4;q(5)=Q5;q(6)=Q6;q(7)=Q7;q(8)=Q8;q(9)=Q9;
          q(10)=Q10;q(11)=Q11;q(12)=Q12;q(13)=Q13;q(14)=Q14;q(15)=Q15;
          uint32_t M[16];
          for(int j=0;j<16;j++) M[j]=rotr(q(j)-q(j-1),S[j])-q(j-4)-F(q(j-1),q(j-2),q(j-3))-K[j];
          unsigned char blk[64];
          for(int j=0;j<16;j++){ blk[4*j]=M[j]; blk[4*j+1]=M[j]>>8; blk[4*j+2]=M[j]>>16; blk[4*j+3]=M[j]>>24; }
          #pragma omp critical
          { printf("%s outer=%ld Q7=%08x d=%08x free Q2=%08x Q15=%08x Q17=%08x Q18=%08x Q19=%08x Q22=%08x Q24=%08x block=",
                   d==0?"HIT":"NEAR",o,Q7,d,Q2,Q15,Q17,Q18,Q19,Q22,Q24);
            for(int j=0;j<64;j++) printf("%02x",blk[j]); printf("\n"); fflush(stdout); }
        }
      }
    }
    printf("OUTER %ld done: trials=2^%d hits=%lu low16_matches=%lu (expect 2^%d)\n",o,q7log,hits,part16,q7log-16);
    fflush(stdout);
  }
  return 0;
}
