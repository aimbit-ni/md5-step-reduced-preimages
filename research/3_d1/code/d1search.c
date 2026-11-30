// d1search.c — N32 preimage search with design D1 (Discovery 2026-09-23).
// Task: MD5 compression, first 32 steps, standard IV, raw 64-byte block, state (A,B,C,D) before
// feed-forward; target E138 n28-t00 = 569fae40d764447e70ada721c2af1a70 (Q28..Q31 below).
// Bindings: Q11=0, Q12=Q13=~0, Q16=Q15, Q19=Q20=Q22=Q23=Q25=Q26=~0. Free: Q15, Q17, Q18.
// Soft binding Q7=Q6 via C30: condition A (k30 == T28 outside Mg) + consistency (Q27&Mg == g*).
// Stage 1: Q15, Q18 = ~0 except a few zeros (set Z of non-neutral Q17 bits); Q17's Z bits fixed -> Q0..Q5.
// Steering: bit-DP over Q6 (4 carry chains) finds all Q6 with A and with Q17(Q6) matching the Z bits.
// Per Q6: 4-block {Q8,Q9,Q24,Q27} solved by linearization mod 2^32-1 (noise table), consistency check;
// consistent: triple {Q10,Q14,Q21} by linearization, then check C18. Hits are printed as blocks.
// Usage: d1search seed outcomes_per_thread threads [zq15 zq18] [Kcand]
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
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
static const int S1[16]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22};
#define A0 0x67452301u
#define B0 0xEFCDAB89u
#define C0 0x98BADCFEu
#define D0 0x10325476u
#define ONES 0xFFFFFFFFu
static const uint32_t T28=0x40ae9f56u, T29=0x701aafc2u, T30=0x21a7ad70u, T31=0x7e4464d7u;
static const uint64_t N=0xFFFFFFFFull;
static inline uint64_t fold(uint64_t x){ x=(x&0xFFFFFFFFull)+(x>>32); x=(x&0xFFFFFFFFull)+(x>>32); return x==N?0:x; }
static inline uint64_t md(int64_t x){ if(x>=0) return fold((uint64_t)x); uint64_t y=fold((uint64_t)(-x)); return y?N-y:0; }
static inline uint64_t mulN(uint64_t a,uint64_t b){ return fold(a*b); }
static uint64_t sm(uint64_t *s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
static uint32_t Mg, c30, c31p, L29c;
static uint64_t pw(int e){ return (1ull<<(((e%32)+32)%32))%N; }
static int64_t egcd(int64_t a,int64_t b,int64_t*x,int64_t*y){ if(!b){*x=1;*y=0;return a;} int64_t x1,y1; int64_t g=egcd(b,a%b,&x1,&y1); *x=y1; *y=x1-(a/b)*y1; return g; }
static uint64_t inv(uint64_t a){ int64_t x,y; int64_t g=egcd((int64_t)a,(int64_t)N,&x,&y); if(g!=1) return 0; return md(x); }
// ---------- 4-block ----------
static uint64_t lam4, lam4i; static int NW; static uint64_t W4[512];
static inline uint32_t phi4(uint32_t Q4,uint32_t Q5,uint32_t Q6,uint32_t u,uint32_t*q8,uint32_t*q9,uint32_t*q24){
  uint32_t Q8=Q6+rotl(rotr(u+1u,20)+2u-K[27]+Q4+(Q6|Q5)+K[8],7);
  uint32_t Q9=u-c31p-1u-Q8-K[12];
  uint32_t Q24=rotr(T28-u,5)-u-K[28]+Q9+K[13];
  *q8=Q8;*q9=Q9;*q24=Q24;
  return rotr(Q24+1u,5)+2u-K[24]-(rotr(Q9-Q8,12)-Q5-Q6-K[9]); }
static inline uint64_t beta4(uint32_t Q4,uint32_t Q5,uint32_t Q6){
  uint64_t k27=md((int64_t)2-K[27]+Q4+(uint64_t)(Q6|Q5)+K[8]);
  uint64_t c8=md((int64_t)Q6+(int64_t)pw(19)+(int64_t)mulN(pw(7),k27));
  uint64_t c9=md(-(int64_t)c31p-1-(int64_t)K[12]-(int64_t)c8);
  uint64_t c24=md((int64_t)mulN(pw(27),T28)-K[28]+(int64_t)c9+K[13]);
  return md((int64_t)mulN(pw(27),md((int64_t)c24+1))+2-(int64_t)K[24]-(int64_t)mulN(pw(20),md((int64_t)c9-(int64_t)c8))+Q5+Q6+K[9]); }
// ---------- triple ----------
typedef struct { uint32_t Q6,Q9,Q8,Q15,Q17,Q18,Q24; } tri_t;
static inline uint32_t phi3(const tri_t*t,uint32_t Q10,uint32_t*q14,uint32_t*q21){
  uint32_t R21=rotr(Q10-t->Q9,17)-t->Q6-F(t->Q9,t->Q8,t->Q6)-K[10]+t->Q17-1u+K[21];
  uint32_t Q21=rotl(R21,9)-1u;
  uint32_t L25=rotr(~t->Q24,9)-Q21-t->Q24-K[25];
  uint32_t Q14=rotl(L25+Q10-1u+K[14],17)-1u;
  *q14=Q14;*q21=Q21;
  return (rotr(~Q21,14)-t->Q18-Q21-K[22])-(rotr(t->Q15-Q14,22)+1u-K[15]); }
static uint64_t lam3, lam3i, lam3g, lam3r;  // g=gcd(lam3,N), r=inverse of lam3/g mod N/g
static int solve3(uint64_t c, uint32_t *xs){ // returns number of solutions (<= g) of lam3*x == c (mod N)
  if(c%lam3g) return 0; uint64_t Ng=N/lam3g; uint64_t x0=((c/lam3g)%Ng)*lam3r%Ng; int n=0;
  for(uint64_t k=0;k<lam3g;k++){ uint64_t x=x0+k*Ng; xs[n++]=(uint32_t)x; if(x==0) xs[n++]=ONES; } return n; }
// ---------- sequential part ----------
static inline void seq(uint32_t Q15,uint32_t Q17,uint32_t Q18,uint32_t*Q){
  uint32_t L19=rotr(ONES-Q18,20)-Q15-((Q18&Q15)|(Q17&~Q15))-K[19]; Q[0]=B0+rotl(L19+A0+F(B0,C0,D0)+K[0],7);
  Q[1]=Q[0]+rotl(1u-Q15-K[16]+D0+F(Q[0],B0,C0)+K[1],12);
  Q[2]=Q[1]+rotl(L29c+C0+F(Q[1],Q[0],B0)+K[2],17);
  Q[3]=Q[2]+rotl(2u-K[26]+B0+F(Q[2],Q[1],Q[0])+K[3],22);
  Q[4]=Q[3]+rotl(2u-K[23]+Q[0]+F(Q[3],Q[2],Q[1])+K[4],7);
  Q[5]=Q[4]+rotl(0u-Q15-(Q17|Q18)-K[20]+Q[1]+F(Q[4],Q[3],Q[2])+K[5],12); }
static inline uint32_t q6_of(const uint32_t*Q,uint32_t Q15,uint32_t Q17){
  return Q[5]+rotl(rotr(Q17-Q15,9)+1u-Q15-K[17]+Q[2]+F(Q[5],Q[4],Q[3])+K[6],17); }
// ---------- steering DP ----------
// find all Q6 with (a + (Q4 ^ (Q6&D))) == T28 outside Mg  and  Q17(Q6) & Zm == zf
typedef struct { uint32_t pre; uint8_t st; } part_t;   // st bits: b(alpha) d(delta) bb(beta) c(gamma)
static int steer(uint32_t a,uint32_t Q4,uint32_t D,uint32_t Q5,uint32_t kap,uint32_t Q15,uint32_t Zm,uint32_t zf,uint32_t*out,int maxout){
  int nout=0; static __thread part_t A_[65536], B_[65536];
  for(int gb=0;gb<2;gb++) for(int gc=0;gc<2;gc++){
    part_t *cur=A_, *nxt=B_; int nc=1; cur[0].pre=0; cur[0].st=(uint8_t)((gb<<2)|(gc<<3));
    for(int j=0;j<32 && nc;j++){
      int m=(j-17)&31, i=(j-8)&31; int nn=0;
      int aj=(a>>j)&1, q4j=(Q4>>j)&1, dj=(D>>j)&1, q5j=(Q5>>j)&1, km=(kap>>m)&1, q15i=(Q15>>i)&1, tj=(T28>>j)&1;
      int needA=!((Mg>>j)&1), needR=(Zm>>i)&1, zfi=(zf>>i)&1;
      for(int p=0;p<nc;p++){ int st=cur[p].st; int b=st&1, d=(st>>1)&1, bb=(st>>2)&1, c=(st>>3)&1;
        if(j==17) bb=0; if(j==8) c=0;
        for(int v=0;v<2;v++){
          int x1=v^q5j^b; int nb=((!v)&q5j)|((!(v^q5j))&b);
          int Fj=q4j^(v&dj); int kj=aj^Fj^d; int nd=(aj&Fj)|(aj&d)|(Fj&d);
          if(needA && kj!=tj) continue;
          int x3=x1^km^bb; int nbb=((!x1)&km)|((!(x1^km))&bb);
          int q17=x3^q15i^c; int ncc=(x3&q15i)|(x3&c)|(q15i&c);
          if(needR && q17!=zfi) continue;
          if(nn<65536){ nxt[nn].pre=cur[p].pre|((uint32_t)v<<j); nxt[nn].st=(uint8_t)(nb|(nd<<1)|(nbb<<2)|(ncc<<3)); nn++; } } }
      part_t *t=cur; cur=nxt; nxt=t; nc=nn; }
    for(int p=0;p<nc;p++){ int st=cur[p].st; int bb=(st>>2)&1, c=(st>>3)&1; if(bb==gb && c==gc && nout<maxout) out[nout++]=cur[p].pre; } }
  return nout; }
// quick reachability for A alone (chain delta over D bits): 1 if some pattern satisfies A
static inline int a_reach(uint32_t a,uint32_t Q4,uint32_t D){
  int R=1; // bitmask of reachable carry values {0,1}: bit0 -> d=0, bit1 -> d=1
  for(int j=0;j<32;j++){ int aj=(a>>j)&1,q4j=(Q4>>j)&1,dj=(D>>j)&1,need=!((Mg>>j)&1),tj=(T28>>j)&1; int NR=0;
    for(int d=0;d<2;d++) if(R>>d&1) for(int v=0;v<=dj;v++){ int Fj=q4j^v; int kj=aj^Fj^d; if(need && kj!=tj) continue; int nd=(aj&Fj)|(aj&d)|(Fj&d); NR|=1<<nd; }
    R=NR; if(!R) return 0; }
  return 1; }
// ---------- verification of all equations for a register vector ----------
static int check_eqs(const uint32_t *Qv, uint32_t *viol){
  uint32_t Qx[36]; // index +4
  Qx[0]=A0;Qx[1]=D0;Qx[2]=C0;Qx[3]=B0; for(int i=0;i<28;i++) Qx[i+4]=Qv[i]; Qx[32]=T28;Qx[33]=T29;Qx[34]=T30;Qx[35]=T31;
  static const int S2[16]={5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20};
  uint32_t vm=0;
  for(int t=16;t<32;t++){ int g=(5*t+1)%16;
    uint32_t w1=rotr(Qx[g+4]-Qx[g+3],S1[g])-Qx[g]-F(Qx[g+3],Qx[g+2],Qx[g+1])-K[g];
    uint32_t w2=rotr(Qx[t+4]-Qx[t+3],S2[t-16])-Qx[t]-G(Qx[t+3],Qx[t+2],Qx[t+1])-K[t];
    if(w1!=w2) vm|=1u<<(t-16); }
  *viol=vm; return vm==0; }
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: d1search seed outcomes_per_thread threads [zq15 zq18] [Kcand]\n"); return 2; }
  uint64_t seed=strtoull(argv[1],0,10); long nout_t=atol(argv[2]); int th=atoi(argv[3]);
  int z15=argc>5?atoi(argv[4]):5, z18=argc>5?atoi(argv[5]):5; int Kc=argc>6?atoi(argv[6]):48;
  omp_set_num_threads(th);
  Mg=T29^T28; c30=rotr(T30-T29,14)+1u-K[30]+K[7]; c31p=rotr(T31-T30,20)-G(T30,T29,T28)-K[31]; L29c=rotr(T29-T28,9)+1u-T28-K[29];
  lam4=md((int64_t)pw(8)-(int64_t)pw(14)-(int64_t)pw(20)-(int64_t)pw(22)); lam4i=inv(lam4);
  if(!lam4i){ fprintf(stderr,"lam4 not invertible\n"); return 1; }
  // noise table for the 4-block (sampled, sorted by frequency)
  { uint64_t s=777; static uint64_t v[1<<20]; static long c[1<<20]; int nv=0;
    for(int i=0;i<4000;i++){ uint32_t Q4=sm(&s),Q5=sm(&s),Q6=sm(&s); uint64_t b=beta4(Q4,Q5,Q6);
      for(int j=0;j<250;j++){ uint32_t u=sm(&s),a,bq,cq; uint64_t ph=phi4(Q4,Q5,Q6,u,&a,&bq,&cq)%N; uint64_t nu=md((int64_t)ph-(int64_t)mulN(lam4,u)-(int64_t)b);
        int k; for(k=0;k<nv;k++) if(v[k]==nu){c[k]++;break;} if(k==nv){v[nv]=nu;c[nv]=1;nv++;} } }
    // select top Kc by count
    NW=0; while(NW<Kc && NW<nv){ int bi=-1; long bc=-1; for(int k=0;k<nv;k++) if(c[k]>bc){bc=c[k];bi=k;} W4[NW++]=mulN(v[bi],lam4i); c[bi]=-2; }
    long tot=0, cov=0; for(int k=0;k<nv;k++){ if(c[k]==-2) continue; } (void)tot;(void)cov;
    fprintf(stderr,"4-block: lam=%08lx inv=%08lx distinct noise=%d using top %d\n",(unsigned long)lam4,(unsigned long)lam4i,nv,NW); }
  // triple lambda: estimate numerically from the dominant difference class (mod N)
  { uint64_t s=99; static uint64_t v[1<<16]; static long c[1<<16]; int nv=0;
    for(int i=0;i<200;i++){ tri_t t={sm(&s),sm(&s),sm(&s),sm(&s),sm(&s),sm(&s),sm(&s)};
      for(int j=0;j<200;j++){ uint32_t x=sm(&s),a,b; uint64_t d=md((int64_t)(phi3(&t,x+1,&a,&b)%N)-(int64_t)(phi3(&t,x,&a,&b)%N));
        int k; for(k=0;k<nv;k++) if(v[k]==d){c[k]++;break;} if(k==nv && nv<(1<<16)){v[nv]=d;c[nv]=1;nv++;} } }
    int bi=0; for(int k=1;k<nv;k++) if(c[k]>c[bi]) bi=k; lam3=v[bi]; lam3i=inv(lam3);
    { int64_t x,y; lam3g=(uint64_t)egcd((int64_t)lam3,(int64_t)N,&x,&y); uint64_t Ng=N/lam3g; int64_t xi,yi; egcd((int64_t)((lam3/lam3g)%Ng),(int64_t)Ng,&xi,&yi); lam3r=(uint64_t)(((xi%(int64_t)Ng)+(int64_t)Ng)%(int64_t)Ng); }
    fprintf(stderr,"triple: lam=%08lx gcd=%lu (share %.2f)\n",(unsigned long)lam3,(unsigned long)lam3g,(double)c[bi]/40000); }
  if(getenv("STEERTEST")){ uint64_t s=seed; int ntest=atoi(getenv("STEERTEST")); long sd=0, sb=0;
    for(int t=0;t<ntest;t++){ uint32_t Q[32]; uint32_t Z15=0,Z18=0; while(__builtin_popcount(Z15)<z15) Z15|=1u<<(sm(&s)&31); while(__builtin_popcount(Z18)<z18) Z18|=1u<<(sm(&s)&31);
      uint32_t Q15=~Z15,Q18=~Z18,Zm=Z15|Z18; uint32_t Q17b=(uint32_t)sm(&s)&Zm; seq(Q15,Q17b,Q18,Q);
      uint32_t a=c30+Q[3], D=Q[5]^Q[4]; uint32_t kap=1u-Q15-K[17]+Q[2]+F(Q[5],Q[4],Q[3])+K[6];
      if(!a_reach(a,Q[4],D)) continue;
      static uint32_t q6s[65536]; int nq=steer(a,Q[4],D,Q[5],kap,Q15,Zm,Q17b,q6s,65536);
      long nb=0; uint32_t P=~Zm; uint32_t sub=0; do { uint32_t Q17=Q17b|sub; uint32_t Q6=q6_of(Q,Q15,Q17); uint32_t k30=c30+Q[3]+F(Q6,Q[5],Q[4]); if(((k30^T28)&~Mg)==0) nb++; sub=(sub-P)&P; } while(sub);
      sd+=nq; sb+=nb; if(nq!=nb) printf("MISMATCH outcome %d: steer=%d brute=%ld |P|=%d\n",t,nq,nb,__builtin_popcount(P)); }
    printf("steer total=%ld brute total=%ld over %d outcomes\n",sd,sb,ntest); return 0; }
  long tot_out=0, tot_reach=0, tot_q6=0, tot_cons=0, tot_trip=0, tot_hit=0, bad=0;
  double t0=omp_get_wtime();
  #pragma omp parallel reduction(+:tot_out,tot_reach,tot_q6,tot_cons,tot_trip,tot_hit,bad)
  { uint64_t s=seed*0x100000001B3ull ^ (uint64_t)(omp_get_thread_num()+1)*0x9E3779B97F4A7C15ull; uint32_t Q[32]; static __thread uint32_t q6s[65536];
    for(long it=0; it<nout_t; it++){
      // stage 1: zero sets
      uint32_t Z15=0,Z18=0; while(__builtin_popcount(Z15)<z15) Z15|=1u<<(sm(&s)&31); while(__builtin_popcount(Z18)<z18) Z18|=1u<<(sm(&s)&31);
      uint32_t Q15=~Z15, Q18=~Z18, Zm=Z15|Z18; uint32_t Q17b=(uint32_t)sm(&s)&Zm;   // Q17's Z bits
      seq(Q15,Q17b,Q18,Q); tot_out++;
      uint32_t a=c30+Q[3], D=Q[5]^Q[4];
      if(!a_reach(a,Q[4],D)) continue;
      tot_reach++; if(getenv("PROF") && atoi(getenv("PROF"))==1) continue;
      uint32_t kap=1u-Q15-K[17]+Q[2]+F(Q[5],Q[4],Q[3])+K[6];
      int nq=steer(a,Q[4],D,Q[5],kap,Q15,Zm,Q17b,q6s,65536);
      if(getenv("PROF") && atoi(getenv("PROF"))==2){ tot_q6+=nq; continue; }
      for(int qi=0;qi<nq;qi++){ uint32_t Q6=q6s[qi];
        uint32_t Q17=Q15+rotl(rotr(Q6-Q[5],17)-kap,9);
        if((Q17&Zm)!=Q17b || q6_of(Q,Q15,Q17)!=Q6){ bad++; continue; }
        uint32_t k30=c30+Q[3]+F(Q6,Q[5],Q[4]); if(((k30^T28)&~Mg)!=0){ bad++; continue; }
        tot_q6++;
        uint32_t gs=(k30^T28)&Mg;
        uint64_t u0=mulN(md(-(int64_t)beta4(Q[4],Q[5],Q6)),lam4i);
        for(int w=0;w<NW;w++){ uint64_t uu=md((int64_t)u0-(int64_t)W4[w]);
          for(int alt=0;alt<(uu==0?2:1);alt++){ uint32_t u=alt?ONES:(uint32_t)uu;
            if((u&Mg)!=gs) continue;
            uint32_t q8,q9,q24; if(phi4(Q[4],Q[5],Q6,u,&q8,&q9,&q24)!=0) continue;
            tot_cons++;
            // triple
            tri_t tr={Q6,q9,q8,Q15,Q17,Q18,q24};
            uint32_t seen[64]; int ns=0;
            for(int smp=0;smp<96;smp++){ uint32_t x=(uint32_t)sm(&s),a1,b1; uint64_t v=md((int64_t)(phi3(&tr,x,&a1,&b1)%N)-(int64_t)mulN(lam3,x));
              int dup=0; for(int k=0;k<ns;k++) if(seen[k]==(uint32_t)v){dup=1;break;} if(dup||ns>=64) continue; seen[ns++]=(uint32_t)v;
              uint32_t xs[16]; int nxs=solve3(md(-(int64_t)v),xs);
              for(int alt2=0;alt2<nxs;alt2++){ uint32_t Q10=xs[alt2]; uint32_t Q14,Q21;
                if(phi3(&tr,Q10,&Q14,&Q21)!=0) continue;
                tot_trip++;
                uint32_t L18=rotr(Q18-Q17,14)-Q14-(Q17&Q15)-K[18]; uint32_t R18=rotr(0u-Q10,22)-Q6-F(Q10,q9,q8)-K[11];
                uint32_t Qv[28]={Q[0],Q[1],Q[2],Q[3],Q[4],Q[5],Q6,Q6,q8,q9,Q10,0,ONES,ONES,Q14,Q15,Q15,Q17,Q18,ONES,ONES,Q21,ONES,ONES,q24,ONES,ONES,u};
                uint32_t viol; check_eqs(Qv,&viol);
                if(L18==R18){ tot_hit++;
                  #pragma omp critical
                  { printf("HIT viol=%04x block=",viol); for(int g=0;g<16;g++){ uint32_t Qx[20]; Qx[0]=A0;Qx[1]=D0;Qx[2]=C0;Qx[3]=B0; for(int i=0;i<16;i++) Qx[i+4]=Qv[i];
                      uint32_t mw=rotr(Qx[g+4]-Qx[g+3],S1[g])-Qx[g]-F(Qx[g+3],Qx[g+2],Qx[g+1])-K[g]; for(int b=0;b<4;b++) printf("%02x",(mw>>(8*b))&0xff); } printf("\n"); fflush(stdout); } }
                else if(viol!=(1u<<2)){ bad++;
                  #pragma omp critical
                  { fprintf(stderr,"UNEXPECTED viol=%04x\n",viol); } }
              } } } } } } }
  double dt=omp_get_wtime()-t0;
  printf("# outcomes=%ld reach=%ld validQ6=%ld consistent=%ld triple=%ld hits=%ld bad=%ld time=%.1fs\n",tot_out,tot_reach,tot_q6,tot_cons,tot_trip,tot_hit,bad,dt);
  printf("# rates: reach/outcome=2^%.2f Q6/outcome=2^%.2f consistent/Q6=2^%.2f triple/consistent=%.2f  outcomes/s=%.3g\n",
    __builtin_log2((double)tot_reach/tot_out), __builtin_log2((double)tot_q6/tot_out), tot_q6? __builtin_log2((double)tot_cons/tot_q6):0.0, tot_cons? (double)tot_trip/tot_cons:0.0, tot_out/dt);
  return 0; }
