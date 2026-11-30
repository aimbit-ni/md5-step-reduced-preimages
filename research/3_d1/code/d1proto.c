// d1proto.c — prototype / rate measurement for design D1 (Discovery 2026-09-23).
// Bindings: Q11=0, Q12=Q13=~0, Q16=Q15, Q19=Q20=Q22=Q23=Q25=Q26=~0. Free: Q15,Q17,Q18.
// Soft binding Q7=Q6: C30 then requires G(T29,T28,Q27) = k30 := c30 + Q3 + F(Q6,Q5,Q4):
//   condition A (21 bits): k30 == T28 outside Mg = T29^T28;  g* = (k30^T28)&Mg fixes Q27's Mg bits.
// With Q7=Q6 the 4-block {Q8,Q9,Q24,Q27} (C27,C31,C28,C24) is mux-free (1-D in u=Q27);
// consistency: root u must have u&Mg == g*. Then triple {Q10,Q14,Q21} (C21,C25,C22), check C18.
// This prototype finds A-instances by filtering (no steering yet) and solves the 4-block by brute force
// over the 2^21 u with u&Mg=g* (ground truth), to measure rates and validate the pipeline.
// Usage: d1proto seed n_consistent_wanted [threads]
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
static inline uint32_t rotl(uint32_t x,int s){ return (x<<s)|(x>>(32-s)); }
static inline uint32_t rotr(uint32_t x,int s){ return (x>>s)|(x<<(32-s)); }
#define F(x,y,z) (((x)&(y))|(~(x)&(z)))
#define G(x,y,z) (((z)&(x))|(~(z)&(y)))
static const uint32_t K[32]={0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,
 0xA8304613,0xFD469501,0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,
 0xA679438E,0x49B40821,0xF61E2562,0xC040B340,0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,
 0xD8A1E681,0xE7D3FBC8,0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905,0xFCEFA3F8,
 0x676F02D9,0x8D2A4C8A};
#define A0 0x67452301u
#define B0 0xEFCDAB89u
#define C0 0x98BADCFEu
#define D0 0x10325476u
#define ONES 0xFFFFFFFFu
static const uint32_t T28=0x40ae9f56u, T29=0x701aafc2u, T30=0x21a7ad70u, T31=0x7e4464d7u;
static uint64_t sm(uint64_t *s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
typedef struct { uint32_t Q[32]; } st_t;   // Q[0..27]
// sequential part: Q0..Q6 from Q15,Q17,Q18
static void seqpart(uint32_t Q15,uint32_t Q17,uint32_t Q18,uint32_t *Q){
  uint32_t L19=rotr(ONES-Q18,20)-Q15-((Q18&Q15)|(Q17&~Q15))-K[19];
  Q[0]=B0+rotl(L19+A0+F(B0,C0,D0)+K[0],7);
  uint32_t L16=1u-Q15-K[16];
  Q[1]=Q[0]+rotl(L16+D0+F(Q[0],B0,C0)+K[1],12);
  uint32_t L29=rotr(T29-T28,9)+1u-T28-K[29];
  Q[2]=Q[1]+rotl(L29+C0+F(Q[1],Q[0],B0)+K[2],17);
  uint32_t L26=2u-K[26];
  Q[3]=Q[2]+rotl(L26+B0+F(Q[2],Q[1],Q[0])+K[3],22);
  uint32_t L23=2u-K[23];
  Q[4]=Q[3]+rotl(L23+Q[0]+F(Q[3],Q[2],Q[1])+K[4],7);
  uint32_t L20=0u-Q15-(Q17|Q18)-K[20];
  Q[5]=Q[4]+rotl(L20+Q[1]+F(Q[4],Q[3],Q[2])+K[5],12);
  uint32_t L17=rotr(Q17-Q15,9)+1u-Q15-K[17];
  Q[6]=Q[5]+rotl(L17+Q[2]+F(Q[5],Q[4],Q[3])+K[6],17);
}
static uint32_t c30, c31p, Mg;
// 4-block residual for given u (Q7=Q6)
static inline uint32_t blk4(const uint32_t *Q, uint32_t u, uint32_t *q8, uint32_t *q9, uint32_t *q24){
  uint32_t Q4=Q[4],Q5=Q[5],Q6=Q[6];
  uint32_t Q8=Q6+rotl(rotr(u+1u,20)+2u-K[27]+Q4+(Q6|Q5)+K[8],7);
  uint32_t Q9=u-c31p-1u-Q8-K[12];
  uint32_t Q24=rotr(T28-u,5)-u-K[28]+Q9+K[13];
  uint32_t r=rotr(Q24+1u,5)+2u-K[24]-(rotr(Q9-Q8,12)-Q5-Q6-K[9]);
  *q8=Q8;*q9=Q9;*q24=Q24; return r; }
int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10); int want=atoi(argv[2]); if(argc>3) omp_set_num_threads(atoi(argv[3]));
  Mg=T29^T28; c30=rotr(T30-T29,14)+1u-K[30]+K[7]; c31p=rotr(T31-T30,20)-G(T30,T29,T28)-K[31];
  fprintf(stderr,"Mg=%08x popcount=%d\n",Mg,__builtin_popcount(Mg));
  long ainst=0, found=0; double t0=omp_get_wtime(); uint64_t trials=0;
  #pragma omp parallel reduction(+:ainst,trials)
  { uint64_t s=seed*0x100000001B3ull ^ (uint64_t)omp_get_thread_num()*0x9E3779B97F4A7C15ull;
    uint32_t Q[32];
    while(1){
      int stop; 
      #pragma omp atomic read
      stop=found;
      if(stop>=want) break;
      uint64_t r1=sm(&s), r2=sm(&s); uint32_t Q15=(uint32_t)r1, Q17=(uint32_t)(r1>>32), Q18=(uint32_t)r2;
      seqpart(Q15,Q17,Q18,Q); trials++;
      uint32_t k30=c30+Q[3]+F(Q[6],Q[5],Q[4]);
      if(((k30^T28)&~Mg)!=0) continue;          // condition A
      ainst++;
      uint32_t gs=(k30^T28)&Mg;
      // brute force u with u&Mg==gs: enumerate the 21 free bits
      uint32_t fm=~Mg; uint32_t sub=0; long roots=0;
      do { uint32_t u=gs|sub; uint32_t q8,q9,q24; if(blk4(Q,u,&q8,&q9,&q24)==0){ roots++;
            #pragma omp critical
            { found++; printf("CONSISTENT seed=%lu Q15=%08x Q17=%08x Q18=%08x u=%08x Q8=%08x Q9=%08x Q24=%08x Q0..6=",
                 (unsigned long)seed,Q15,Q17,Q18,u,q8,q9,q24); for(int i=0;i<7;i++) printf("%08x ",Q[i]); printf("\n"); fflush(stdout); } }
           sub=(sub-fm)&fm; } while(sub);
    }
  }
  double dt=omp_get_wtime()-t0;
  printf("# trials=%lu A-instances=%ld consistent=%ld time=%.1fs  A-rate=2^%.2f  consistent/A=2^%.2f\n",(unsigned long)trials,ainst,found,dt,
    ainst? __builtin_log2((double)ainst/trials):0.0, found&&ainst? __builtin_log2((double)found/ainst):0.0);
  return 0; }
