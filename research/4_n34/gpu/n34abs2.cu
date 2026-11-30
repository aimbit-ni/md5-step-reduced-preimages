// n34abs2.cu — n34abs.cu with precomputed solve offsets (2026-09-24): x0 = (A - c*nu) mod (N/g) with c = lam^-1
// (3 and 5 are invertible modulo N/3 and N/5), residue classes of nu mod g prefiltered. Same results as n34abs.cu.
// n34abs.cu — GPU search for N34 (MD5 compression steps 0..33, standard IV, no padding; target E138 n28-t00 read as
// 34-step state) with design F1 + absorption (Discovery 2026-09-24). Port of ../n34abs2.c.
// Per outer pair (Q17,Q18) (counter-based RNG): early chain -> Q9 from the absorbed C31 (F(Q11,Q10,Q9) := Q9, linear
// mod N = 2^32-1 up to carry noise) -> Q24, Q11 -> weight filter wt(Q11) <= WMAX -> 3-block {C21,C22,C25} (linear mod N,
// gcd 5) -> true C31 (absorption check) -> all equations checked generically -> C18 (hit) + 12-bit near-hit counters.
// Build: nvcc -O3 -arch=native -o n34abs n34abs.cu        Emulation on CPU: g++ -O2 -x c++ -DEMU -o n34emu n34abs.cu
// Run:   n34abs <seed> <batch0> <batches> <iters> <grid> <block> <wmax> <maxseconds> <noisefile>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint32_t u32; typedef uint64_t u64;
#ifdef EMU
#define __global__
#define __device__
#define __constant__
#define __host__
static inline u32 atomicAdd(u32*a,u32 v){ u32 o=*a; *a+=v; return o; }
static inline unsigned long long atomicAdd(unsigned long long*a,unsigned long long v){ unsigned long long o=*a; *a+=v; return o; }
#define POPC(x) __builtin_popcount(x)
#else
#define POPC(x) __popc(x)
#endif
#define O 0xFFFFFFFFu
#define MAXN1 64
#define MAXN3 256
__constant__ u32 cK[64];
__constant__ u32 cNT1[MAXN1]; __constant__ u32 cNT3[MAXN3]; __constant__ int cN1, cN3;
__constant__ u32 cOF1[MAXN1]; __constant__ u32 cOF3[MAXN3]; __constant__ u32 cCL1[MAXN1]; __constant__ u32 cCL3[MAXN3]; __constant__ u32 cCI[2];
__constant__ u32 cC[16];   // precomputed constants, see host
__constant__ u64 cLam[4];  // lam31/3, inv31, lam3/5, inv3
enum { C_W32=0, C_W29, C_W26, C_W23, C_W30, C_Q27, C_W27, C_W31, C_T30, C_T31, C_T32, C_T33, C_IVA, C_IVB, C_IVC, C_IVD };
__device__ __host__ static inline u32 rl(u32 x,int c){ return (x<<c)|(x>>(32-c)); }
__device__ __host__ static inline u32 rr(u32 x,int c){ return (x>>c)|(x<<(32-c)); }
__device__ __host__ static inline u32 Ff(u32 x,u32 y,u32 z){ return (x&y)|(~x&z); }
__device__ __host__ static inline u32 Gf(u32 x,u32 y,u32 z){ return (x&z)|(y&~z); }
__device__ __host__ static inline u32 Hf(u32 x,u32 y,u32 z){ return x^y^z; }
// arithmetic modulo N = 2^32-1 on normalized residues in [0,N)
__device__ __host__ static inline u32 nrm(u64 x){ x=(x&0xFFFFFFFFull)+(x>>32); x=(x&0xFFFFFFFFull)+(x>>32); return (u32)(x==0xFFFFFFFFull?0:x); }
__device__ __host__ static inline u32 addN(u32 a,u32 b){ return nrm((u64)a+b); }
__device__ __host__ static inline u32 subN(u32 a,u32 b){ return nrm((u64)a+(0xFFFFFFFFu-nrm(b))); }
__device__ __host__ static inline u32 negN(u32 a){ return subN(0,a); }
__device__ __host__ static inline u32 shN(u32 a,int k){ u32 v=nrm(a); return nrm(k?(u64)((v<<k)|(v>>(32-k))):(u64)v); } // a*2^k
__device__ __host__ static inline u32 mulN(u32 a,u32 b){ return nrm((u64)nrm(a)*(u64)b); }
struct St { u32 q[38]; u32 cA,cB,cC; };
#define Q(i) s.q[(i)+4]
__device__ __host__ static inline void early(St&s,u32 f17,u32 f18,const u32*K,const u32*C){
  Q(-4)=C[C_IVA]; Q(-1)=C[C_IVB]; Q(-2)=C[C_IVC]; Q(-3)=C[C_IVD];
  Q(12)=Q(13)=Q(19)=Q(20)=Q(22)=Q(23)=Q(25)=Q(26)=O; Q(28)=Q(29)=Q(30)=C[C_T30]; Q(31)=C[C_T31]; Q(32)=C[C_T32]; Q(33)=C[C_T33];
  Q(17)=f17; Q(18)=f18;
  Q(15)=0u-(Q(17)|Q(18))-K[20]-C[C_W32]; Q(16)=Q(15);
  u32 w19=rr(Q(19)-Q(18),20)-Q(15)-Gf(Q(18),Q(17),Q(16))-K[19];
  Q(0)=Q(-1)+rl(w19+Q(-4)+Ff(Q(-1),Q(-2),Q(-3))+K[0],7);
  u32 w16=0u-Q(12)-Q(15)-K[16];                                              // rr(0,5) - Q12 - G(Q15,.,~0)=Q15
  Q(1)=Q(0)+rl(w16+Q(-3)+Ff(Q(0),Q(-1),Q(-2))+K[1],12);
  Q(2)=Q(1)+rl(C[C_W29]+Q(-2)+Ff(Q(1),Q(0),Q(-1))+K[2],17);
  Q(3)=Q(2)+rl(C[C_W26]+Q(-1)+Ff(Q(2),Q(1),Q(0))+K[3],22);
  Q(4)=Q(3)+rl(C[C_W23]+Q(0)+Ff(Q(3),Q(2),Q(1))+K[4],7);
  u32 w20=rr(Q(20)-Q(19),5)-Q(16)-Gf(Q(19),Q(18),Q(17))-K[20];
  Q(5)=Q(4)+rl(w20+Q(1)+Ff(Q(4),Q(3),Q(2))+K[5],12);
  u32 w17=rr(Q(17)-Q(16),9)-Q(13)-Q(15)-K[17];                               // G(Q16,Q15,.) with Q16=Q15 -> Q15
  Q(6)=Q(5)+rl(w17+Q(2)+Ff(Q(5),Q(4),Q(3))+K[6],17);
  Q(7)=Q(6)+rl(C[C_W30]+Q(3)+Ff(Q(6),Q(5),Q(4))+K[7],22);
  Q(27)=C[C_Q27];
  Q(8)=Q(7)+rl(C[C_W27]+Q(4)+Ff(Q(7),Q(6),Q(5))+K[8],7);
  s.cA=Q(5)+Ff(Q(8),Q(7),Q(6))+K[9]+2u-K[24];
  s.cC=K[13]+rr(C[C_T30]-Q(27),5)-Q(27)-K[28];
  s.cB=Q(8)+K[12]+C[C_W31]; }
__device__ __host__ static inline u32 g31(const St&s,u32 x){ u32 X=x-Q(8); u32 Y=rr(X,12)-s.cA; u32 Q24=rl(Y,5)-1u; u32 Q11=Q24-x-s.cC; u32 R=rr(~Q11,7)-s.cB; return R-x; }
__device__ __host__ static inline u32 mu31(const St&s){ // g31 at x=0 in mod-N arithmetic
  u32 X=negN(Q(8)); u32 Y=subN(shN(X,20),s.cA); u32 Q24=subN(shN(Y,5),1); u32 Q11=subN(Q24,s.cC); u32 R=subN(shN(negN(Q11),25),s.cB); return R; }
struct Blk { u32 Q9,Q11,Q24,F987; };
__device__ __host__ static inline void blk(const St&s,const Blk&b,u32 x,const u32*K,u32*Q14,u32*Q10){
  u32 w22=rr(~x,14)-Q(18)-x-K[22]; *Q14=Q(15)-rl(w22+b.Q11-1u+K[15],22);
  u32 w25=rr(~b.Q24,9)-x-b.Q24-K[25]; *Q10=rr(*Q14+1u,17)+1u-K[14]-w25; }
__device__ __host__ static inline u32 h21(const St&s,const Blk&b,u32 x,const u32*K){ u32 Q14,Q10; blk(s,b,x,K,&Q14,&Q10);
  return (rr(x+1u,9)-Q(17)+1u-K[21]) - (rr(Q10-b.Q9,17)-Q(6)-b.F987-K[10]); }
__device__ __host__ static inline u32 mu3(const St&s,const Blk&b,const u32*K){ // h21 at x=0 mod N
  u32 w22=subN(subN(negN(Q(18)),0),K[22]);                                   // rr(~0,14)=rr(O,14)=O=0 mod N; -Q18 - 0 - K22
  u32 Q14=subN(Q(15),shN(addN(subN(addN(w22,b.Q11),1),K[15]),22));
  u32 w25=subN(subN(shN(negN(b.Q24),23),b.Q24),K[25]);                      // rr(~Q24,9) = -Q24*2^23 mod N
  u32 Q10=subN(addN(subN(addN(shN(addN(Q14,1),15),1),K[14]),0),w25);
  u32 L=addN(subN(shN(1,23),Q(17)),subN(1,K[21]));
  u32 Rr=subN(subN(subN(shN(subN(Q10,b.Q9),15),Q(6)),b.F987),K[10]);
  return subN(L,Rr); }
__device__ __host__ static inline int shf(int t){ int r=t>>4, k=t&3;
  if(r==0) return k==0?7:k==1?12:k==2?17:22; if(r==1) return k==0?5:k==1?9:k==2?14:20;
  if(r==2) return k==0?4:k==1?11:k==2?16:23; return k==0?6:k==1?10:k==2?15:21; }
__device__ __host__ static inline u32 wgen(const St&s,int t,const u32*K){
  u32 f= t<16? Ff(Q(t-1),Q(t-2),Q(t-3)) : t<32? Gf(Q(t-1),Q(t-2),Q(t-3)) : Hf(Q(t-1),Q(t-2),Q(t-3));
  return rr(Q(t)-Q(t-1),shf(t)) - Q(t-4) - f - K[t]; }
__device__ __host__ static inline int partner(int t){ int g= t<16?t:(t<32?(5*t+1)%16:(3*t+5)%16); if(t>=32){ for(int u=16;u<32;u++) if((5*u+1)%16==g) return u; } return g; }
__device__ __host__ static inline u64 smx(u64 z){ z+=0x9E3779B97F4A7C15ull; z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
enum { S_PAIRS=0, S_Q9, S_SKIPW, S_BLK, S_ABS, S_BAD, S_N12LO, S_N12HI, S_HITS, S_NST };
#define HITW 32
__global__ void kern(u64 seed,u64 base,int iters,u32 wmax,unsigned long long*stats,u32*hitbuf,u32*nhit,u32 hitcap
#ifdef EMU
  ,int gtid
#endif
  ){
#ifdef EMU
  int tid=gtid; const u32*K=cK; const u32*C=cC; const u32*NT1=cNT1; const u32*NT3=cNT3; int n1=cN1, n3=cN3;
#else
  int tid=blockIdx.x*blockDim.x+threadIdx.x; const u32*K=cK; const u32*C=cC; const u32*NT1=cNT1; const u32*NT3=cNT3; int n1=cN1, n3=cN3;
#endif
  const u32 g1=3, N1g=0x55555555u, g3=5, N3g=0x33333333u; (void)g1; (void)g3;
  unsigned long long st[S_NST]={0};
  for(int it=0;it<iters;it++){
    u64 p=base+(u64)tid*(u64)iters+(u64)it; u64 r=smx(seed^smx(p)); St s; early(s,(u32)r,(u32)(r>>32),K,C); st[S_PAIRS]++;
    u32 mu=mu31(s); u32 sol[4]; int ns=0;
    u32 mr=(3u-(mu%3u))%3u; u32 A1=(u32)(((u64)(N1g-(u32)((u64)mu%N1g))%N1g*(u64)cCI[0])%N1g);   // A = -c*mu mod N/3
    for(int k=0;k<n1 && ns<4;k++){ if(cCL1[k]!=mr) continue; u32 x0=A1>=cOF1[k]? A1-cOF1[k] : A1+N1g-cOF1[k];
      for(u32 j=0;j<g1;j++){ u32 x=x0+j*N1g; if(g31(s,x)==0){ int d=0; for(int m=0;m<ns;m++) if(sol[m]==x) d=1; if(!d && ns<4) sol[ns++]=x; }
        if(x==0 && g31(s,O)==0){ int d=0; for(int m=0;m<ns;m++) if(sol[m]==O) d=1; if(!d && ns<4) sol[ns++]=O; } } }
    st[S_Q9]+=ns;
    for(int i=0;i<ns;i++){ Blk b; b.Q9=sol[i]; u32 X=b.Q9-Q(8), Y=rr(X,12)-s.cA; b.Q24=rl(Y,5)-1u; b.Q11=b.Q24-b.Q9-s.cC; b.F987=Ff(b.Q9,Q(8),Q(7));
      if(POPC(b.Q11)>(int)wmax){ st[S_SKIPW]++; continue; }
      u32 m3=mu3(s,b,K); u32 s3[4]; int n3s=0;
      u32 mr3=(5u-(m3%5u))%5u; u32 A3=(u32)(((u64)(N3g-(u32)((u64)m3%N3g))%N3g*(u64)cCI[1])%N3g);
      for(int k=0;k<n3 && n3s<4;k++){ if(cCL3[k]!=mr3) continue; u32 x0=A3>=cOF3[k]? A3-cOF3[k] : A3+N3g-cOF3[k];
        for(u32 j=0;j<g3;j++){ u32 x=x0+j*N3g; if(h21(s,b,x,K)==0){ int d=0; for(int m=0;m<n3s;m++) if(s3[m]==x) d=1; if(!d && n3s<4) s3[n3s++]=x; } } }
      st[S_BLK]+=n3s;
      for(int j=0;j<n3s;j++){ u32 Q14,Q10; blk(s,b,s3[j],K,&Q14,&Q10);
        u32 R=rr(~b.Q11,7)-s.cB; if(Ff(b.Q11,Q10,b.Q9)!=R) continue;       // true C31
        st[S_ABS]++;
        Q(9)=b.Q9; Q(24)=b.Q24; Q(11)=b.Q11; Q(21)=s3[j]; Q(14)=Q14; Q(10)=Q10;
        int bad=0; for(int t=16;t<34;t++){ if(t==18) continue; if(wgen(s,t,K)!=wgen(s,partner(t),K)) bad=1; }
        if(bad){ st[S_BAD]++; continue; }
        u32 d18=wgen(s,18,K)-wgen(s,partner(18),K); if(!(d18&0xFFFu)) st[S_N12LO]++; if(!(d18>>20)) st[S_N12HI]++;
        if(d18==0){ st[S_HITS]++; u32 h=atomicAdd(nhit,1u); if(h<hitcap){ for(int r2=0;r2<30;r2++) hitbuf[h*HITW+r2]=Q(r2); hitbuf[h*HITW+30]=(u32)p; hitbuf[h*HITW+31]=(u32)(p>>32); } } } } }
  for(int k=0;k<S_NST;k++) if(st[k]) atomicAdd(&stats[k],st[k]); }
// ---------------- host ----------------
static u32 hK[64], hC[16]; static u64 hLam[4];
static u64 gcdu(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
static u64 invmod(u64 a,u64 m){ __int128 t=0,nt=1; __int128 r=m, nr=a%m; while(nr){ __int128 q=r/nr, tmp=t-q*nt; t=nt; nt=tmp; tmp=r-q*nr; r=nr; nr=tmp; } if(r!=1) return 0; if(t<0) t+=m; return (u64)t; }
static void host_consts(void){
  for(int i=0;i<64;i++) hK[i]=(u32)(fabs(sin(i+1.0))*4294967296.0);
  u32 T30=0x40ae9f56u, T31=0x701aafc2u, T32=0x21a7ad70u, T33=0x7e4464d7u;
  hC[C_T30]=T30; hC[C_T31]=T31; hC[C_T32]=T32; hC[C_T33]=T33; hC[C_IVA]=0x67452301u; hC[C_IVB]=0xEFCDAB89u; hC[C_IVC]=0x98BADCFEu; hC[C_IVD]=0x10325476u;
  hC[C_W32]=rr(T32-T31,4)-T30-Hf(T31,T30,T30)-hK[32];
  hC[C_W29]=rr(T30-T30,9)-O-Gf(T30,0,O)-hK[29];
  hC[C_W26]=rr(O-O,5)-O-Gf(O,0,O)-hK[26];
  hC[C_W23]=rr(O-O,20)-O-Gf(O,0,O)-hK[23];
  hC[C_W30]=rr(T30-T30,14)-O-Gf(T30,T30,0)-hK[30];
  u32 w33=rr(T33-T32,11)-T30-Hf(T32,T31,T30)-hK[33]; u32 Q27=rl(w33-2u+hK[27],20)-1u; hC[C_Q27]=Q27;
  hC[C_W27]=rr(Q27-O,20)-O-Gf(O,O,0)-hK[27];
  hC[C_W31]=rr(T31-T30,20)-Q27-Gf(T30,T30,T30)-hK[31];
  // linear coefficients (constants): lam31 = 2^25 - 2^18 - 1, lam3 from the 3-block
  u64 N=0xFFFFFFFFull; u64 lam31=((1ull<<25)+N-(1ull<<18)+N-1)%N;
  u64 g=gcdu(lam31,N); hLam[0]=lam31; hLam[1]=invmod((lam31/g)%(N/g),N/g);
  if(g!=3){ fprintf(stderr,"unexpected gcd lam31 %llu\n",(unsigned long long)g); exit(1); }
  hLam[2]=0; hLam[3]=0; }
static int read_noise(const char*fn,u32*n1,int*k1,u32*n3,int*k3){ FILE*f=fopen(fn,"r"); if(!f) return 0; int a,b; if(fscanf(f,"%d %d",&a,&b)!=2) return 0;
  for(int i=0;i<a;i++) if(fscanf(f,"%x",&n1[i])!=1) return 0; for(int i=0;i<b;i++) if(fscanf(f,"%x",&n3[i])!=1) return 0; *k1=a; *k3=b; fclose(f); return 1; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
int main(int argc,char**argv){
  if(argc<10){ fprintf(stderr,"usage: n34abs seed batch0 batches iters grid block wmax maxseconds noisefile [lam3]\n"); return 2; }
  u64 seed=strtoull(argv[1],0,10), b0=strtoull(argv[2],0,10), nb=strtoull(argv[3],0,10); int iters=atoi(argv[4]); int grid=atoi(argv[5]), block=atoi(argv[6]);
  u32 wmax=atoi(argv[7]); double maxs=atof(argv[8]); host_consts();
  u32 n1[MAXN1], n3[MAXN3]; int k1,k3; if(!read_noise(argv[9],n1,&k1,n3,&k3)){ fprintf(stderr,"noise file\n"); return 2; }
  if(argc>10){ u64 N=0xFFFFFFFFull; u64 lam3=strtoull(argv[10],0,16); u64 g=gcdu(lam3,N); if(g!=5){ fprintf(stderr,"lam3 gcd %llu\n",(unsigned long long)g); return 2; }
    hLam[2]=lam3; hLam[3]=invmod((lam3/g)%(N/g),N/g); } else { fprintf(stderr,"need lam3\n"); return 2; }
  printf("n34abs: seed %llu batches %llu..%llu iters %d grid %d block %d wmax %u noise %d/%d lam3 %llx\n",(unsigned long long)seed,(unsigned long long)b0,(unsigned long long)(b0+nb-1),iters,grid,block,wmax,k1,k3,(unsigned long long)hLam[2]);
  u32 hitcap=1024; unsigned long long hs[S_NST]; u32 hn=0, printed=0;
  u32 of1[MAXN1], of3[MAXN3], cl1[MAXN1], cl3[MAXN3], ci[2];
  { u64 N=0xFFFFFFFFull; u64 m1=N/3, m3=N/5; u64 c1=invmod(hLam[0]%m1,m1), c3=invmod(hLam[2]%m3,m3);
    if(!c1||!c3){ fprintf(stderr,"inverse failed\n"); return 2; } ci[0]=(u32)c1; ci[1]=(u32)c3;
    for(int k=0;k<k1;k++){ cl1[k]=n1[k]%3u; of1[k]=(u32)(((u64)n1[k]%m1)*c1%m1); }
    for(int k=0;k<k3;k++){ cl3[k]=n3[k]%5u; of3[k]=(u32)(((u64)n3[k]%m3)*c3%m3); } }
#ifdef EMU
  memcpy((void*)cOF1,of1,4*k1); memcpy((void*)cOF3,of3,4*k3); memcpy((void*)cCL1,cl1,4*k1); memcpy((void*)cCL3,cl3,4*k3); memcpy((void*)cCI,ci,8);
  memcpy((void*)cK,hK,sizeof hK); memcpy((void*)cC,hC,sizeof hC); memcpy((void*)cLam,hLam,sizeof hLam); memcpy((void*)cNT1,n1,4*k1); memcpy((void*)cNT3,n3,4*k3);
  *(int*)&cN1=k1; *(int*)&cN3=k3;
  unsigned long long*stats=(unsigned long long*)calloc(S_NST,8); u32*hitbuf=(u32*)calloc(hitcap*HITW,4); u32*nhit=(u32*)calloc(1,4);
#else
  cudaMemcpyToSymbol(cK,hK,sizeof hK); cudaMemcpyToSymbol(cC,hC,sizeof hC); cudaMemcpyToSymbol(cLam,hLam,sizeof hLam);
  cudaMemcpyToSymbol(cNT1,n1,4*k1); cudaMemcpyToSymbol(cNT3,n3,4*k3); cudaMemcpyToSymbol(cN1,&k1,4); cudaMemcpyToSymbol(cN3,&k3,4);
  cudaMemcpyToSymbol(cOF1,of1,4*k1); cudaMemcpyToSymbol(cOF3,of3,4*k3); cudaMemcpyToSymbol(cCL1,cl1,4*k1); cudaMemcpyToSymbol(cCL3,cl3,4*k3); cudaMemcpyToSymbol(cCI,ci,8);
  unsigned long long*stats; u32*hitbuf; u32*nhit; cudaMalloc(&stats,S_NST*8); cudaMemset(stats,0,S_NST*8); cudaMalloc(&hitbuf,hitcap*HITW*4); cudaMalloc(&nhit,4); cudaMemset(nhit,0,4);
#endif
  double t0=now(); u64 per=(u64)grid*block*iters;
  for(u64 b=b0;b<b0+nb;b++){ u64 base=b*per;
#ifdef EMU
    for(int t=0;t<grid*block;t++) kern(seed,base,iters,wmax,stats,hitbuf,nhit,hitcap,t);
    memcpy(hs,stats,sizeof hs); hn=*nhit;
#else
    kern<<<grid,block>>>(seed,base,iters,wmax,stats,hitbuf,nhit,hitcap); cudaDeviceSynchronize();
    cudaError_t e=cudaGetLastError(); if(e!=cudaSuccess){ fprintf(stderr,"CUDA error %s\n",cudaGetErrorString(e)); return 1; }
    cudaMemcpy(hs,stats,sizeof hs,cudaMemcpyDeviceToHost); cudaMemcpy(&hn,nhit,4,cudaMemcpyDeviceToHost);
#endif
    double dt=now()-t0;
    if((b-b0)%16==15 || b==b0+nb-1 || hn>printed){ printf("batch=%llu t=%.1fs pairs=%llu q9=%llu skipw=%llu blk=%llu abs=%llu bad=%llu n12lo=%llu n12hi=%llu hits=%llu pairs/s=%.3g abs/s=%.1f\n",
        (unsigned long long)b,dt,hs[S_PAIRS],hs[S_Q9],hs[S_SKIPW],hs[S_BLK],hs[S_ABS],hs[S_BAD],hs[S_N12LO],hs[S_N12HI],hs[S_HITS],hs[S_PAIRS]/dt,hs[S_ABS]/dt); fflush(stdout); }
    if(hn>printed){ u32 hb[HITW]; for(u32 h=printed;h<hn && h<hitcap;h++){
#ifdef EMU
        memcpy(hb,hitbuf+h*HITW,sizeof hb);
#else
        cudaMemcpy(hb,hitbuf+h*HITW,sizeof hb,cudaMemcpyDeviceToHost);
#endif
        printf("HIT pairidx=%llu Q=",(unsigned long long)hb[30]|((unsigned long long)hb[31]<<32)); for(int r=0;r<30;r++) printf("%08x",hb[r]);
        // message block from round-1 windows w0..w15 (Q0..Q15 and IV)
        printf(" block="); { St s; for(int r=0;r<30;r++) s.q[r+4]=hb[r]; s.q[0]=hC[C_IVA]; s.q[3]=hC[C_IVB]; s.q[2]=hC[C_IVC]; s.q[1]=hC[C_IVD];
          s.q[34]=hC[C_T30]; s.q[35]=hC[C_T31]; s.q[36]=hC[C_T32]; s.q[37]=hC[C_T33];
          for(int t=0;t<16;t++){ u32 w=wgen(s,t,hK); for(int k=0;k<4;k++) printf("%02x",(w>>(8*k))&0xFF); } }
        printf("\n"); fflush(stdout); }
      printed=hn; if(getenv("STOP_ON_HIT")) break; }
    if(dt>maxs) break; }
  printf("done t=%.1fs\n",now()-t0); return 0; }
