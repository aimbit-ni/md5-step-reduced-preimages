// n34abs2.c — n34abs.c with fast arithmetic modulo N = 2^32-1 (ones' complement: rotations and end-around carry
// instead of 128-bit division), otherwise identical logic (2026-09-24).
// n34abs.c — N34 via design F1 with "absorption" (Discovery 2026-09-24).
// F1: bindings Q12=Q13=Q19=Q20=Q22=Q23=Q25=Q26=~0, Q16=Q15, Q28=Q29=T30 (TF); outer (Q17,Q18) -> early chain Q15,Q0..Q8
// (Q27 constant). Idea: assume the FATAL mux absorbs, F(Q11,Q10,Q9) = Q9. Then C31 reads Q9 = R(Q9) with
// R = RR(~Q11,7) - B, Q11 = Q24 - Q9 - C, Q24 = RL(RR(Q9-Q8,12) - A, 5) - 1: a 1-D equation that is linear modulo
// N = 2^32-1 up to carry noise (lambda = 1 + 2^18 - 2^25, gcd 3). Solve it (noise table), then the 3-block
// {C21,C22,C25} (linear mod N in Q21, lambda3 = 0x6f7fc0, gcd 5), then check the true C31 (absorption holds with
// probability ~2^-13.3 expected) and finally the residual check C18.
// Modes: noise <samples> <seed>              build noise tables for both 1-D equations (printed, top entries)
//        bf <pairs> <seed>                   compare solver vs brute force over all 2^32 values (slow, few pairs)
//        run <pairs> <seed> [K1 K3]          main loop, statistics; prints any full hit (all equations incl. C18)
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint32_t u32; typedef uint64_t u64;
static u32 K[64]; static const int S[64]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22,5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20,
 4,11,16,23,4,11,16,23,4,11,16,23,4,11,16,23,6,10,15,21,6,10,15,21,6,10,15,21,6,10,15,21};
static inline u32 rl(u32 x,int c){ return (x<<c)|(x>>(32-c)); }
static inline u32 rr(u32 x,int c){ return (x>>c)|(x<<(32-c)); }
static inline u32 F(u32 x,u32 y,u32 z){ return (x&y)|(~x&z); }
static inline u32 G(u32 x,u32 y,u32 z){ return (x&z)|(y&~z); }
static inline u32 H(u32 x,u32 y,u32 z){ return x^y^z; }
#define O 0xFFFFFFFFu
static const u64 N=0xFFFFFFFFull;
static inline u64 nrm(u64 x){ x=(x&0xFFFFFFFFull)+(x>>32); x=(x&0xFFFFFFFFull)+(x>>32); return x==0xFFFFFFFFull?0:x; }
static inline u64 md(u64 x){ return nrm(x); }
static inline u64 addN(u64 a,u64 b){ return nrm(a+b); }
static inline u64 subN(u64 a,u64 b){ return nrm(a+(0xFFFFFFFFull-nrm(b))); }
static inline u64 p2N(int k){ return ((u64)1<<(k%32)); }                   // 2^k mod N (2^32 = 1), marker for rotations
static inline u64 mulN(u64 a,u64 b){ // fast path: b is a power of two -> rotation of the normalized residue
  if(b && !(b&(b-1))){ int k=__builtin_ctzll(b); u32 v=(u32)nrm(a); return nrm((u64)((v<<k)|(k?(v>>(32-k)):0))); }
  return (u64)(((__uint128_t)nrm(a)*b)%N); }
static u64 powN(u64 b,u64 e,u64 m){ __uint128_t r=1, x=b%m; while(e){ if(e&1) r=(r*x)%m; x=(x*x)%m; e>>=1; } return (u64)r; }
static u64 gcdu(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
static u64 invmod(u64 a,u64 m){ // extended Euclid
  __int128 t=0,nt=1; __int128 r=m, nr=a%m; while(nr){ __int128 q=r/nr, tmp=t-q*nt; t=nt; nt=tmp; tmp=r-q*nr; r=nr; nr=tmp; } if(r!=1) return 0; if(t<0) t+=m; return (u64)t; }
static u32 Q[38];
#define q(i) Q[(i)+4]
static const u32 T30=0x40ae9f56u, T31=0x701aafc2u, T32=0x21a7ad70u, T33=0x7e4464d7u;
static int gfun(int t){ return t<16?t:(t<32?(5*t+1)%16:(3*t+5)%16); }
static int partner(int t){ int g=gfun(t); if(t>=32){ for(int u=16;u<32;u++) if((5*u+1)%16==g) return u; } return g; }
static u32 wgen(int t){ u32 f= t<16? F(q(t-1),q(t-2),q(t-3)) : t<32? G(q(t-1),q(t-2),q(t-3)) : H(q(t-1),q(t-2),q(t-3));
  return rr(q(t)-q(t-1),S[t]) - q(t-4) - f - K[t]; }
static u32 W31, cA, cB, cC;
static void init(void){ for(int i=0;i<64;i++) K[i]=(u32)(fabs(sin(i+1.0))*4294967296.0);
  q(-4)=0x67452301u; q(-1)=0xEFCDAB89u; q(-2)=0x98BADCFEu; q(-3)=0x10325476u; q(30)=T30; q(31)=T31; q(32)=T32; q(33)=T33;
  for(int r=0;r<30;r++) q(r)=0; q(12)=q(13)=q(19)=q(20)=q(22)=q(23)=q(25)=q(26)=O; q(28)=q(29)=T30; }
static void early(u32 f17,u32 f18){
  q(17)=f17; q(18)=f18;
  u32 w32=rr(T32-T31,4)-q(28)-H(T31,T30,q(29))-K[32];
  q(15)=0u-(q(17)|q(18))-K[20]-w32; q(16)=q(15);
  u32 w19=rr(q(19)-q(18),20)-q(15)-G(q(18),q(17),q(16))-K[19];
  q(0)=q(-1)+rl(w19+q(-4)+F(q(-1),q(-2),q(-3))+K[0],7);
  u32 w16=rr(q(16)-q(15),5)-q(12)-G(q(15),0,q(13))-K[16];
  q(1)=q(0)+rl(w16+q(-3)+F(q(0),q(-1),q(-2))+K[1],12);
  u32 w29=rr(q(29)-q(28),9)-q(25)-G(q(28),0,q(26))-K[29];
  q(2)=q(1)+rl(w29+q(-2)+F(q(1),q(0),q(-1))+K[2],17);
  u32 w26=rr(q(26)-q(25),5)-q(22)-G(q(25),0,q(23))-K[26];
  q(3)=q(2)+rl(w26+q(-1)+F(q(2),q(1),q(0))+K[3],22);
  u32 w23=rr(q(23)-q(22),20)-q(19)-G(q(22),0,q(20))-K[23];
  q(4)=q(3)+rl(w23+q(0)+F(q(3),q(2),q(1))+K[4],7);
  u32 w20=rr(q(20)-q(19),5)-q(16)-G(q(19),q(18),q(17))-K[20];
  q(5)=q(4)+rl(w20+q(1)+F(q(4),q(3),q(2))+K[5],12);
  u32 w17=rr(q(17)-q(16),9)-q(13)-G(q(16),q(15),0)-K[17];
  q(6)=q(5)+rl(w17+q(2)+F(q(5),q(4),q(3))+K[6],17);
  u32 w30=rr(q(30)-q(29),14)-q(26)-G(q(29),q(28),0)-K[30];
  q(7)=q(6)+rl(w30+q(3)+F(q(6),q(5),q(4))+K[7],22);
  u32 w33=rr(T33-T32,11)-q(29)-H(T32,T31,T30)-K[33];
  q(27)=rl(w33-2u+K[27],20)-1u;
  u32 w27=rr(q(27)-q(26),20)-q(23)-G(q(26),q(25),0)-K[27];
  q(8)=q(7)+rl(w27+q(4)+F(q(7),q(6),q(5))+K[8],7);
  W31=rr(q(31)-q(30),20)-q(27)-G(q(30),q(29),q(28))-K[31];
  cA=q(5)+F(q(8),q(7),q(6))+K[9]+2u-K[24];
  cC=K[13]+rr(T30-q(27),5)-q(27)-K[28];
  cB=q(8)+K[12]+W31; }
// ---- 1-D equation A: g(x) = R(x) - x with the absorbed C31 (x = Q9) ----
static inline u32 g31(u32 x){ u32 X=x-q(8); u32 Y=rr(X,12)-cA; u32 Q24=rl(Y,5)-1u; u32 Q11=Q24-x-cC; u32 R=rr(~Q11,7)-cB; return R-x; }
static inline u64 g31N(u64 x){ // same formula in arithmetic mod N (no carries): exact linear function lam*x + mu
  u64 X=subN(x,q(8)); u64 Y=subN(mulN(X,p2N(20)),cA); u64 Q24=subN(mulN(Y,p2N(5)),1); u64 Q11=subN(subN(Q24,x),cC);
  u64 R=subN(mulN(subN(0,Q11),p2N(25)),cB); return subN(R,x); }
// ---- 1-D equation B: 3-block in Q21 given Q9, Q11, Q24 ----
static u32 bQ9,bQ11,bQ24,bF987;
static inline void blk(u32 x,u32*Q14,u32*Q10){ u32 w22=rr(~x,14)-q(18)-x-K[22]; *Q14=q(15)-rl(w22+bQ11-1u+K[15],22);
  u32 w25=rr(~bQ24,9)-x-bQ24-K[25]; *Q10=rr(*Q14+1u,17)+1u-K[14]-w25; }
static inline u32 h21(u32 x){ u32 Q14,Q10; blk(x,&Q14,&Q10); return (rr(x+1u,9)-q(17)+1u-K[21]) - (rr(Q10-bQ9,17)-q(6)-bF987-K[10]); }
static inline u64 h21N(u64 x){
  u64 w22=subN(subN(subN(mulN(subN(0,x),p2N(18)),q(18)),x),K[22]);
  u64 Q14=subN(q(15),mulN(addN(subN(addN(w22,bQ11),1),K[15]),p2N(22)));
  u64 w25=subN(subN(subN(mulN(subN(0,bQ24),p2N(23)),x),bQ24),K[25]);
  u64 Q10=subN(addN(subN(addN(mulN(addN(Q14,1),p2N(15)),1),K[14]),0),w25);
  u64 L=addN(subN(mulN(addN(x,1),p2N(23)),q(17)),subN(1,K[21]));
  u64 Rr=subN(subN(subN(mulN(subN(Q10,bQ9),p2N(15)),q(6)),bF987),K[10]);
  return subN(L,Rr); }
static u64 LAM31, LAM3, MU31, MU3;
// noise tables: nu = (value mod N) - (linear mod N), collected at random points
#define MAXNT 4096
static u64 nt31[MAXNT], nt3[MAXNT]; static int nnt31, nnt3;
static uint64_t sm(uint64_t*s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
typedef struct { u64 v; long c; } vc_t;
static int cmpvc(const void*a,const void*b){ long x=((vc_t*)a)->c, y=((vc_t*)b)->c; return x<y?1:x>y?-1:0; }
static void build_noise(long samples,uint64_t seed,int K1,int K3,int verbose){
  static vc_t h1[1<<16], h3[1<<16]; int n1=0,n3=0; uint64_t s=seed;
  for(long i=0;i<samples;i++){ if(i%64==0){ early((u32)sm(&s),(u32)sm(&s)); }
    u32 x=(u32)sm(&s); u64 nu=subN(md(g31(x)),g31N(x));
    int f=0; for(int k=0;k<n1;k++) if(h1[k].v==nu){ h1[k].c++; f=1; break; } if(!f && n1<(1<<16)){ h1[n1].v=nu; h1[n1].c=1; n1++; }
    bQ9=(u32)sm(&s); bQ11=(u32)sm(&s); bQ24=(u32)sm(&s); bF987=F(q(8),q(7),bQ9)^((u32)sm(&s)&0); // F constant per Q9
    u32 y=(u32)sm(&s); u64 nu3=subN(md(h21(y)),h21N(y));
    f=0; for(int k=0;k<n3;k++) if(h3[k].v==nu3){ h3[k].c++; f=1; break; } if(!f && n3<(1<<16)){ h3[n3].v=nu3; h3[n3].c=1; n3++; } }
  qsort(h1,n1,sizeof(vc_t),cmpvc); qsort(h3,n3,sizeof(vc_t),cmpvc);
  nnt31= n1<K1?n1:K1; nnt3= n3<K3?n3:K3; long c1=0,c3=0;
  for(int k=0;k<nnt31;k++){ nt31[k]=h1[k].v; c1+=h1[k].c; } for(int k=0;k<nnt3;k++){ nt3[k]=h3[k].v; c3+=h3[k].c; }
  if(verbose) printf("noise C31: %d distinct, top %d cover %.4f | 3-block: %d distinct, top %d cover %.4f\n",n1,nnt31,(double)c1/samples,n3,nnt3,(double)c3/samples); }
// solve lam*x = -(mu+nu) mod N for all nu in table; verify exactly with f; returns distinct solutions
static int solve1d(u64 lam,u64 gunused,u64 mu,const u64*nt,int nn,u32 (*f)(u32),u32*out,int maxo){
  u64 g=gcdu(lam,N); u64 Np=N/g, lamp=(lam/g)%Np, inv=invmod(lamp,Np); int no=0; (void)gunused;
  for(int k=0;k<nn;k++){ u64 t=subN(0,addN(mu,nt[k])); if(t%g) continue; u64 x0=mulN((t/g)%Np,inv)%Np;
    for(u64 j=0;j<g;j++){ u64 r=x0+j*Np; if(r>=N) r%=N; u32 cand[2]; int nc=0; cand[nc++]=(u32)r; if(r==0) cand[nc++]=O;
      for(int c=0;c<nc;c++){ u32 x=cand[c]; if(f(x)==0){ int dup=0; for(int d=0;d<no;d++) if(out[d]==x) dup=1; if(!dup && no<maxo) out[no++]=x; } } } }
  return no; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static int check_all_but(int skip){ int bad=0; for(int t=16;t<34;t++){ if(t==skip) continue; if(wgen(t)!=wgen(partner(t))) bad|=1<<(t-16); } return bad; }
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: n34abs noise|bf|run <n> <seed> [K1 K3]\n"); return 2; }
  init(); LAM31=subN(addN(1,p2N(18)),p2N(25)); LAM3=subN(subN(subN(p2N(23),p2N(20)),p2N(15)),p2N(6));
  long n=atol(argv[2]); uint64_t seed=strtoull(argv[3],0,10); int K1=argc>4?atoi(argv[4]):256, K3=argc>5?atoi(argv[5]):256;
  if(!strcmp(argv[1],"noise")){ build_noise(n,seed,K1,K3,1); return 0; }
  build_noise(2000000,seed^0x5eedull,K1,K3,1);
  uint64_t s=seed; long pairs=0, nq9=0, nq21=0, abs_ok=0, hits=0, bad=0, skipw=0, near12=0, nearhi12=0; double t0=now(); int WMAX=getenv("WMAX")?atoi(getenv("WMAX")):32;
  if(!strcmp(argv[1],"bf")){ // completeness check: brute force g31 over 2^32 and h21 for one Q9
    for(long p=0;p<n;p++){ early((u32)sm(&s),(u32)sm(&s)); MU31=g31N(0); LAM31=subN(g31N(1),MU31); u32 sol[64]; int ns=solve1d(LAM31,3,MU31,nt31,nnt31,g31,sol,64);
      long bfc=0; u32 bfs[64]; int nbf=0; u32 x=0; do { if(g31(x)==0){ bfc++; if(nbf<64) bfs[nbf++]=x; } x++; } while(x!=0);
      int found=0; for(int i=0;i<nbf;i++) for(int j=0;j<ns;j++) if(bfs[i]==sol[j]) found++;
      printf("pair %ld: brute force %ld solutions of absorbed C31, solver %d, common %d\n",p,bfc,ns,found);
      if(nbf>0){ bQ9=bfs[0]; u32 X=bQ9-q(8), Y=rr(X,12)-cA; bQ24=rl(Y,5)-1u; bQ11=bQ24-bQ9-cC; bF987=F(bQ9,q(8),q(7));
        MU3=h21N(0); LAM3=subN(h21N(1),MU3); u32 s3[64]; int n3s=solve1d(LAM3,5,MU3,nt3,nnt3,h21,s3,64);
        long c3=0; int f3=0; u32 y=0; do { if(h21(y)==0){ c3++; for(int j=0;j<n3s;j++) if(s3[j]==y) f3++; } y++; } while(y!=0);
        printf("         3-block for Q9=%08x: brute force %ld, solver %d, common %d\n",bQ9,c3,n3s,f3); } fflush(stdout); }
    return 0; }
  if(!strcmp(argv[1],"run")){
    for(long p=0;p<n;p++){ early((u32)sm(&s),(u32)sm(&s)); pairs++; MU31=g31N(0); LAM31=subN(g31N(1),MU31);
      u32 sol[64]; int ns=solve1d(LAM31,3,MU31,nt31,nnt31,g31,sol,64); nq9+=ns;
      for(int i=0;i<ns;i++){ bQ9=sol[i]; u32 X=bQ9-q(8), Y=rr(X,12)-cA; bQ24=rl(Y,5)-1u; bQ11=bQ24-bQ9-cC; bF987=F(bQ9,q(8),q(7));
        if(__builtin_popcount(bQ11)>WMAX){ skipw++; continue; }   // absorption needs Q10 = Q9 on the one-bits of Q11
        MU3=h21N(0); LAM3=subN(h21N(1),MU3); u32 s3[64]; int n3s=solve1d(LAM3,5,MU3,nt3,nnt3,h21,s3,64); nq21+=n3s;
        for(int j=0;j<n3s;j++){ u32 Q14,Q10; blk(s3[j],&Q14,&Q10);
          q(9)=bQ9; q(24)=bQ24; q(11)=bQ11; q(21)=s3[j]; q(14)=Q14; q(10)=Q10;
          u32 R=rr(~bQ11,7)-cB; if(F(bQ11,Q10,bQ9)!=R) continue;      // true C31 (absorption must hold)
          abs_ok++; int b=check_all_but(18); if(b){ bad++; if(bad<5) fprintf(stderr,"equation mask %05x fails\n",b); continue; }
          { u32 d18=wgen(18)-wgen(partner(18)); if(!(d18&0xFFFu)) near12++; if(!(d18>>20)) nearhi12++; }
          if(wgen(18)==wgen(partner(18))){ hits++; printf("HIT Q=");
            for(int r=0;r<30;r++) printf("%08x",q(r)); printf("\n"); fflush(stdout); } } } }
    double dt=now()-t0;
    printf("run: WMAX %d, %ld pairs in %.1fs (%.3g/s), Q9 sols %.4f/pair, skipped by weight %ld, 3-block sols %.4f/solved Q9, absorbed C31 %ld (= 2^%.2f per pair), bad %ld, hits %ld\n",
      WMAX,pairs,dt,pairs/dt,(double)nq9/pairs,skipw,(nq9-skipw)?(double)nq21/(nq9-skipw):0.0,abs_ok,abs_ok?log2((double)abs_ok/pairs):-99.0,bad,hits);
    printf("C18 near hits: low12 %ld, high12 %ld (expected %.2f each)\n",near12,nearhi12,abs_ok/4096.0);
    return 0; }
  return 2; }
