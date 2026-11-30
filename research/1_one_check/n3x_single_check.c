// MD5-N30/N31 preimage search via the single-check construction (same bindings as N29/E277).
// Task: first N steps (N=30 or 31) of the MD5 compression function, standard IV, one raw
// 64-byte block, no padding, state (A,B,C,D) before feed-forward. Q_i = register B after step i.
// Bindings: Q12=0, Q13=~0, Q16=Q15, Q20=~0, Q23=Q22. Residual check C18: W18 == M11.
// N30: free Q7(inner),Q15,Q17,Q18,Q19,Q22,Q24,Q25 ; N31: free Q24(inner),Q15,Q17,Q18,Q19,Q22,Q25,Q26.
// Usage: n3x_single_check N A B C D seed outer_begin outer_end [threads] [nearbits] [innerlog2]
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
static inline uint32_t rotl(uint32_t x, int s){ return (x<<s)|(x>>(32-s)); }
static inline uint32_t rotr(uint32_t x, int s){ return (x>>s)|(x<<(32-s)); }
#define F(x,y,z) (((x)&(y))|(~(x)&(z)))
#define G(x,y,z) (((z)&(x))|(~(z)&(y)))
static const uint32_t K[32]={0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,
 0xA8304613,0xFD469501,0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,
 0xA679438E,0x49B40821,0xF61E2562,0xC040B340,0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,
 0xD8A1E681,0xE7D3FBC8,0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905,0xFCEFA3F8,
 0x676F02D9,0x8D2A4C8A};
static const int S[16]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22};
#define A0 0x67452301u
#define B0 0xEFCDAB89u
#define C0 0x98BADCFEu
#define D0 0x10325476u
#define ONES 0xFFFFFFFFu
static uint64_t splitmix64(uint64_t *s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull);
  z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
static void emit(const char*tag,int N,long o,uint32_t inner,uint32_t d,const uint32_t*q16,
                 const uint32_t*fr){
  uint32_t Q[20]; // Q[-4..15] at index +4
  Q[0]=A0;Q[1]=D0;Q[2]=C0;Q[3]=B0; for(int i=0;i<16;i++) Q[i+4]=q16[i];
  unsigned char blk[64];
  for(int j=0;j<16;j++){ uint32_t m=rotr(Q[j+4]-Q[j+3],S[j])-Q[j]-F(Q[j+3],Q[j+2],Q[j+1])-K[j];
    blk[4*j]=m; blk[4*j+1]=m>>8; blk[4*j+2]=m>>16; blk[4*j+3]=m>>24; }
  #pragma omp critical
  { printf("%s N=%d outer=%ld inner=%08x d=%08x free",tag,N,o,inner,d);
    for(int k=0;k<8;k++) printf(" %08x",fr[k]); printf(" block=");
    for(int j=0;j<64;j++) printf("%02x",blk[j]); printf("\n"); fflush(stdout); }
}
int main(int argc,char**argv){
  if(argc<9){ fprintf(stderr,"usage: N A B C D seed ob oe [threads] [nearbits] [innerlog2]\n"); return 2; }
  int N=atoi(argv[1]);
  uint32_t TA=strtoul(argv[2],0,16),TB=strtoul(argv[3],0,16),TC=strtoul(argv[4],0,16),TD=strtoul(argv[5],0,16);
  uint64_t seed=strtoull(argv[6],0,10); long ob=atol(argv[7]),oe=atol(argv[8]);
  if(argc>9) omp_set_num_threads(atoi(argv[9]));
  int nearbits=argc>10?atoi(argv[10]):32; int ilog=argc>11?atoi(argv[11]):32;
  const uint32_t nearmask=nearbits>=32?ONES:((1u<<nearbits)-1); const int64_t ni=1ll<<ilog;
  if(N!=30 && N!=31){ fprintf(stderr,"N must be 30 or 31\n"); return 2; }
  // target registers: Q[N-4]=A, Q[N-3]=D, Q[N-2]=C, Q[N-1]=B
  for(long o=ob;o<oe;o++){
    uint64_t st=seed*0x100000001B3ull ^ (uint64_t)o*0x9E3779B97F4A7C15ull ^ (uint64_t)N*0xD1B54A32D192ED03ull;
    uint64_t r1=splitmix64(&st),r2=splitmix64(&st),r3=splitmix64(&st),r4=splitmix64(&st);
    uint64_t hits=0,part16=0;
    if(N==30){
      const uint32_t T26=TA,T27=TD,T28=TC,T29=TB;
      const uint32_t Q15=(uint32_t)r1,Q17=(uint32_t)(r1>>32),Q18=(uint32_t)r2,Q19=(uint32_t)(r2>>32),
                     Q22=(uint32_t)r3,Q24=(uint32_t)(r3>>32),Q25=(uint32_t)r4;
      const uint32_t Q12=0,Q13=ONES,Q16=Q15,Q20=ONES,Q23=Q22;
      uint32_t W19=rotr(Q19-Q18,20)-Q15-G(Q18,Q17,Q16)-K[19];
      uint32_t Q0=B0+rotl(A0+F(B0,C0,D0)+K[0]+W19,7);
      uint32_t W16=0u-Q15-K[16];
      uint32_t Q1=Q0+rotl(D0+F(Q0,B0,C0)+K[1]+W16,12);
      uint32_t W29=rotr(T29-T28,9)-Q25-G(T28,T27,T26)-K[29];
      uint32_t Q2=Q1+rotl(C0+F(Q1,Q0,B0)+K[2]+W29,17);
      uint32_t W26=rotr(T26-Q25,14)-Q22-G(Q25,Q24,Q23)-K[26];
      uint32_t Q3=Q2+rotl(B0+F(Q2,Q1,Q0)+K[3]+W26,22);
      uint32_t W23=0u-Q19-Q22-K[23];
      uint32_t Q4=Q3+rotl(Q0+F(Q3,Q2,Q1)+K[4]+W23,7);
      uint32_t W20=rotr(Q20-Q19,5)-Q16-G(Q19,Q18,Q17)-K[20];
      uint32_t Q5=Q4+rotl(Q1+F(Q4,Q3,Q2)+K[5]+W20,12);
      uint32_t W17=rotr(Q17-Q16,9)-Q13-Q15-K[17];
      uint32_t Q6=Q5+rotl(Q2+F(Q5,Q4,Q3)+K[6]+W17,17);
      uint32_t W27=rotr(T27-T26,20)-Q23-G(T26,Q25,Q24)-K[27];
      uint32_t W24=rotr(Q24-Q23,5)-Q20-Q22-K[24];
      uint32_t W28=rotr(T28-T27,5)-Q24-G(T27,T26,Q25)-K[28];
      const uint32_t c10=rotr(Q13-Q12,12)-K[13]-W28;
      const uint32_t g21=Q18|Q19, c25=rotr(Q25-Q24,9)-(Q22&Q24)-K[25];
      const uint32_t c18a=rotr(Q18-Q17,14)-(Q15&Q17)-K[18];
      #pragma omp parallel for schedule(static) reduction(+:hits,part16)
      for(int64_t ii=0;ii<ni;ii++){
        uint32_t Q7=(uint32_t)ii;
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
          if((d&nearmask)==0){ if(d==0) hits++;
            uint32_t q16[16]={Q0,Q1,Q2,Q3,Q4,Q5,Q6,Q7,Q8,Q9,Q10,Q11,Q12,Q13,Q14,Q15};
            uint32_t f8[8]={Q7,Q15,Q17,Q18,Q19,Q22,Q24,Q25};
            emit(d==0?"HIT":"NEAR",N,o,Q7,d,q16,f8); } }
      }
    } else { // N==31
      const uint32_t T27=TA,T28=TD,T29=TC,T30=TB;
      const uint32_t Q15=(uint32_t)r1,Q17=(uint32_t)(r1>>32),Q18=(uint32_t)r2,Q19=(uint32_t)(r2>>32),
                     Q22=(uint32_t)r3,Q25=(uint32_t)(r3>>32),Q26=(uint32_t)r4;
      const uint32_t Q12=0,Q13=ONES,Q16=Q15,Q20=ONES,Q23=Q22;
      uint32_t W19=rotr(Q19-Q18,20)-Q15-G(Q18,Q17,Q16)-K[19];
      uint32_t Q0=B0+rotl(A0+F(B0,C0,D0)+K[0]+W19,7);
      uint32_t W16=0u-Q15-K[16];
      uint32_t Q1=Q0+rotl(D0+F(Q0,B0,C0)+K[1]+W16,12);
      uint32_t W29=rotr(T29-T28,9)-Q25-G(T28,T27,Q26)-K[29];
      uint32_t Q2=Q1+rotl(C0+F(Q1,Q0,B0)+K[2]+W29,17);
      uint32_t W23=0u-Q19-Q22-K[23];
      uint32_t W20=rotr(Q20-Q19,5)-Q16-G(Q19,Q18,Q17)-K[20];
      uint32_t W17=rotr(Q17-Q16,9)-Q13-Q15-K[17];
      uint32_t W30=rotr(T30-T29,14)-Q26-G(T29,T28,T27)-K[30];
      const uint32_t g21=Q18|Q19, c18a=rotr(Q18-Q17,14)-(Q15&Q17)-K[18];
      const uint32_t c26=rotr(Q26-Q25,14)-Q22-K[26], c27=rotr(T27-Q26,20)-Q22-K[27];
      const uint32_t c28=rotr(T28-T27,5)-K[28];
      const uint32_t c10b=rotr(Q13-Q12,12)-K[13];
      #pragma omp parallel for schedule(static) reduction(+:hits,part16)
      for(int64_t ii=0;ii<ni;ii++){
        uint32_t Q24=(uint32_t)ii;
        uint32_t W26=c26-G(Q25,Q24,Q23);
        uint32_t Q3=Q2+rotl(B0+F(Q2,Q1,Q0)+K[3]+W26,22);
        uint32_t Q4=Q3+rotl(Q0+F(Q3,Q2,Q1)+K[4]+W23,7);
        uint32_t Q5=Q4+rotl(Q1+F(Q4,Q3,Q2)+K[5]+W20,12);
        uint32_t Q6=Q5+rotl(Q2+F(Q5,Q4,Q3)+K[6]+W17,17);
        uint32_t Q7=Q6+rotl(Q3+F(Q6,Q5,Q4)+K[7]+W30,22);
        uint32_t W27=c27-G(Q26,Q25,Q24);
        uint32_t Q8=Q7+rotl(Q4+F(Q7,Q6,Q5)+K[8]+W27,7);
        uint32_t W24=rotr(Q24-Q23,5)-Q20-Q22-K[24];
        uint32_t Q9=Q8+rotl(Q5+F(Q8,Q7,Q6)+K[9]+W24,12);
        uint32_t W28=c28-Q24-G(T27,Q26,Q25);
        uint32_t Q10=c10b-W28-Q9;
        uint32_t M10=rotr(Q10-Q9,17)-Q6-F(Q9,Q8,Q7)-K[10];
        uint32_t Q21=Q20+rotl(Q17+g21+K[21]+M10,9);
        uint32_t W25=rotr(Q25-Q24,9)-Q21-(Q22&Q24)-K[25];
        uint32_t Q14=Q13+rotl(Q10+K[14]+W25,17);
        uint32_t W22=rotr(Q22-Q21,14)-Q18-((Q19&Q21)|~Q19)-K[22];
        uint32_t Q11=rotr(Q15-Q14,22)-Q14-K[15]-W22;
        uint32_t W18=c18a-Q14;
        uint32_t M11=rotr(Q11-Q10,22)-Q7-F(Q10,Q9,Q8)-K[11];
        uint32_t d=W18^M11;
        if((d&0xFFFF)==0){ part16++;
          if((d&nearmask)==0){ if(d==0) hits++;
            uint32_t q16[16]={Q0,Q1,Q2,Q3,Q4,Q5,Q6,Q7,Q8,Q9,Q10,Q11,Q12,Q13,Q14,Q15};
            uint32_t f8[8]={Q24,Q15,Q17,Q18,Q19,Q22,Q25,Q26};
            emit(d==0?"HIT":"NEAR",N,o,Q24,d,q16,f8); } }
      }
    }
    printf("OUTER N=%d %ld done: trials=2^%d hits=%lu low16_matches=%lu (expect 2^%d)\n",N,o,ilog,hits,part16,ilog-16);
    fflush(stdout);
  }
  return 0;
}
