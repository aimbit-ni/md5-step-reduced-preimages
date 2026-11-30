// d1noise.c — linearization of the D1 4-block modulo N=2^32-1 (Discovery 2026-09-23).
// phi(u) = C24 residual after u=Q27 -> Q8 (C27) -> Q9 (C31) -> Q24 (C28), with Q7=Q6.
// Claim: phi(u) = lam*u + beta + nu(u) (mod N) with lam = 2^8-2^14-2^20-2^22 and nu from a small set.
// Measures: distinct nu values and coverage of the top-K values over random instances and random u.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static inline uint32_t rotl(uint32_t x,int s){ return (x<<s)|(x>>(32-s)); }
static inline uint32_t rotr(uint32_t x,int s){ return (x>>s)|(x<<(32-s)); }
#define G(x,y,z) (((z)&(x))|(~(z)&(y)))
static const uint32_t K[32]={0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,
 0xA8304613,0xFD469501,0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,
 0xA679438E,0x49B40821,0xF61E2562,0xC040B340,0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,
 0xD8A1E681,0xE7D3FBC8,0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905,0xFCEFA3F8,
 0x676F02D9,0x8D2A4C8A};
static const uint32_t T28=0x40ae9f56u, T29=0x701aafc2u, T30=0x21a7ad70u, T31=0x7e4464d7u;
static const uint64_t N=0xFFFFFFFFull;
static inline uint64_t md(int64_t x){ int64_t r=x% (int64_t)N; if(r<0) r+=N; return (uint64_t)r; }
static inline uint64_t mul(uint64_t a,uint64_t b){ return (a*b)%N; }
static uint64_t sm(uint64_t *s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
static uint32_t c31p;
static inline uint32_t phi(uint32_t Q4,uint32_t Q5,uint32_t Q6,uint32_t u){
  uint32_t Q8=Q6+rotl(rotr(u+1u,20)+2u-K[27]+Q4+(Q6|Q5)+K[8],7);
  uint32_t Q9=u-c31p-1u-Q8-K[12];
  uint32_t Q24=rotr(T28-u,5)-u-K[28]+Q9+K[13];
  return rotr(Q24+1u,5)+2u-K[24]-(rotr(Q9-Q8,12)-Q5-Q6-K[9]); }
// noise-free constant beta (all carries zero), computed mod N
static uint64_t pw(int e){ return (1ull<<(e%32))%N; }
static uint64_t beta_of(uint32_t Q4,uint32_t Q5,uint32_t Q6){
  uint64_t k27=md((int64_t)2-K[27]+Q4+(uint64_t)(Q6|Q5)+K[8]);
  uint64_t c8=md((int64_t)Q6+ mul(pw(19),1) + mul(pw(7),k27));           // Q8 = 2^19 u + c8
  uint64_t c9=md(-(int64_t)c31p-1-(int64_t)K[12]-(int64_t)c8);            // Q9 = (1-2^19) u + c9
  uint64_t c24=md((int64_t)mul(pw(27),T28) - K[28] + (int64_t)c9 + K[13]); // Q24 = (-2^27-1+1-2^19) u + c24
  // residual = 2^27 (Q24+1) + 2 - K24 - 2^20 (Q9-Q8) + Q5 + Q6 + K9
  return md((int64_t)mul(pw(27),md((int64_t)c24+1)) + 2 - (int64_t)K[24] - (int64_t)mul(pw(20),md((int64_t)c9-(int64_t)c8)) + Q5 + Q6 + K[9]); }
typedef struct { uint64_t v; long c; } hc_t;
static int cmpc(const void*a,const void*b){ long x=((hc_t*)a)->c, y=((hc_t*)b)->c; return (y>x)-(y<x); }
int main(int argc,char**argv){
  c31p=rotr(T31-T30,20)-G(T30,T29,T28)-K[31];
  uint64_t lam=md((int64_t)pw(8)-(int64_t)pw(14)-(int64_t)pw(20)-(int64_t)pw(22));
  printf("lam=%08lx\n",(unsigned long)lam);
  uint64_t s=12345; int NI=atoi(argv[1]), NU=atoi(argv[2]);
  static hc_t H[1<<20]; int nh=0; long tot=0;
  for(int i=0;i<NI;i++){ uint32_t Q4=sm(&s),Q5=sm(&s),Q6=sm(&s); uint64_t b=beta_of(Q4,Q5,Q6);
    for(int j=0;j<NU;j++){ uint32_t u=sm(&s); uint64_t ph=phi(Q4,Q5,Q6,u)%N;
      uint64_t nu=md((int64_t)ph-(int64_t)mul(lam,u)-(int64_t)b);
      int k; for(k=0;k<nh;k++) if(H[k].v==nu){ H[k].c++; break; } if(k==nh && nh<(1<<20)){ H[nh].v=nu; H[nh].c=1; nh++; } tot++; } }
  qsort(H,nh,sizeof(hc_t),cmpc);
  printf("distinct nu=%d over %ld samples\n",nh,tot);
  long acc=0; for(int k=0;k<nh;k++){ acc+=H[k].c; if(k<8||k==15||k==31||k==63||k==127||k==nh-1) printf("top%-4d nu=%08lx cnt=%ld cum=%.3f\n",k+1,(unsigned long)H[k].v,H[k].c,(double)acc/tot); }
  return 0; }
