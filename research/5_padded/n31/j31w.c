// j31w.c — j31g.c plus a witness mode (2026-09-24): j31w witness <o> <X> <u> <Q12> rebuilds block 2 from 4 words.
// j31g.c — j31.c with the target hash as a parameter (env J31_H = 32 hex chars, digest byte order).
// j31.c — padded N31 (MD5 steps 0..30, standard padding, feed-forward), two-block message, design J.
// Discovery 2026-09-23. Block 2 has a free chaining value CV = (A,B,C,D) = (Q-4, Q-1, Q-2, Q-3); block 1 is
// found afterwards for that CV (unpadded N31 tool, E278). Target H = 0c8337a797343a5fa4766fb34dc89c81.
// Last block: 55 message bytes (total L = 119 bytes): W13 = 0x80xxxxxx, W14 = 952, W15 = 0.
// Hard bindings: Q-1=0, Q2=0, Q3=~0, Q5=Q4, Q9=0, Q10=~0, Q13=~0, Q15=~0, Q16=~0, Q18=0, Q19=~0, Q22=~0, Q25=Q24.
// Soft binding: Q0 = X with at most ZMAX zero bits.
// Per (Q21 option, X): enumerate u = Q-4 over 2^32, W13 target from C28, table lookup of Q12 (all Q12 whose
// W13 has top byte 0x80); 3-block (C16, C29, L2) by guessing (~X & Q-2) and an exact mod (2^32-1) solve for
// Q-2; 5-block (C17, C18, C20, C21, C30) by a 2x2 linear solve mod 2^32-1 over the top-K carry-noise pairs,
// every candidate checked exactly; then C23 -> Q23, C27 -> Q8, single residual check C24.
// Usage: j31 test <seed>            (self-tests: noise coverage, 3-block, pipeline with full equation check)
//        j31 run <seed> <zmax> <maxpairs> <K> [firstpair]
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>
static uint32_t K[64];
static const int S1[16]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22};
static const int S2[16]={5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20};
#define ONES 0xFFFFFFFFu
static inline uint32_t rl(uint32_t x,int s){ return (x<<s)|(x>>(32-s)); }
static inline uint32_t rr(uint32_t x,int s){ return (x>>s)|(x<<(32-s)); }
#define F(x,y,z) (((x)&(y))|(~(x)&(z)))
#define G(x,y,z) (((x)&(z))|((y)&~(z)))
static uint32_t HA=0xa737830cu, HB=0x5f3a3497u, HC=0xb36f76a4u, HD=0x819cc84du;
#define W14C 952u
static const uint32_t Q21OPT[4]={0x4870f7bbu,0x7ba42aeeu,0xaed75e21u,0xe20a9154u};
// ---------------- arithmetic mod N = 2^32-1 ----------------
static const uint64_t N=0xFFFFFFFFull;
static inline uint64_t fold(uint64_t x){ x=(x&N)+(x>>32); x=(x&N)+(x>>32); return x==N?0:x; }
static inline uint64_t md(int64_t x){ if(x>=0) return fold((uint64_t)x); uint64_t y=fold((uint64_t)(-x)); return y?N-y:0; }
static inline uint64_t mulN(uint64_t a,uint64_t b){ return fold(a*b); }
static inline uint64_t addN(uint64_t a,uint64_t b){ return fold(a+b); }
static inline uint64_t subN(uint64_t a,uint64_t b){ return fold(a+N-b); }
static inline uint64_t pw(int e){ return 1ull<<(((e%32)+32)%32); }
static int64_t egcd(int64_t a,int64_t b,int64_t*x,int64_t*y){ if(!b){*x=1;*y=0;return a;} int64_t x1,y1; int64_t g=egcd(b,a%b,&x1,&y1); *x=y1; *y=x1-(a/b)*y1; return g; }
static uint64_t invN(uint64_t a){ int64_t x,y; int64_t g=egcd((int64_t)a,(int64_t)N,&x,&y); if(g!=1) return 0; return md(x); }
static uint64_t sm(uint64_t *s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
// ---------------- full equation check (Qx[i+4] = Q_i, i=-4..30) ----------------
static int check_all(const uint32_t *Qx, uint32_t *W){
  for(int t=0;t<16;t++) W[t]=rr(Qx[t+4]-Qx[t+3],S1[t])-Qx[t]-F(Qx[t+3],Qx[t+2],Qx[t+1])-K[t];
  int bad=0;
  for(int t=16;t<31;t++){ int g=(5*t+1)%16; uint32_t w2=rr(Qx[t+4]-Qx[t+3],S2[t-16])-Qx[t]-G(Qx[t+3],Qx[t+2],Qx[t+1])-K[t]; if(w2!=W[g]) bad|=1<<(t-16); }
  if(W[14]!=W14C) bad|=1<<20; if(W[15]!=0) bad|=1<<21; if((W[13]>>24)!=0x80u) bad|=1<<22;
  if((uint32_t)(Qx[31]+Qx[0])!=HA) bad|=1<<23; if((uint32_t)(Qx[34]+Qx[3])!=HB) bad|=1<<24;
  if((uint32_t)(Qx[33]+Qx[2])!=HC) bad|=1<<25; if((uint32_t)(Qx[32]+Qx[1])!=HD) bad|=1<<26;
  return bad; }
// independent forward run: 31 MD5 steps from CV with block W, returns H = state + CV
static void md5_31(const uint32_t cv[4], const uint32_t *W, uint32_t h[4]){
  uint32_t a=cv[0],b=cv[1],c=cv[2],d=cv[3];
  for(int t=0;t<31;t++){ uint32_t f; int g, s;
    if(t<16){ f=(b&c)|(~b&d); g=t; s=S1[t]; } else { f=(b&d)|(c&~d); g=(5*t+1)%16; s=S2[t-16]; }
    uint32_t nb=b+rl(a+f+K[t]+W[g],s); a=d; d=c; c=b; b=nb; }
  h[0]=a+cv[0]; h[1]=b+cv[1]; h[2]=c+cv[2]; h[3]=d+cv[3]; }
// ---------------- Q12 table ----------------
static uint32_t *tab_off, *tab_val;
static inline void q12_derive(uint32_t Q12,uint32_t*Q14,uint32_t*Q11,uint32_t*W13){
  uint32_t q14=rl(W14C+Q12+K[14]-1u,17)-1u;
  uint32_t q11=rr(~q14,22)-(q14|Q12)-K[15];
  *Q14=q14; *Q11=q11; *W13=rr(~Q12,12)-(q11|~Q12)-K[13]; }
static void build_table(void){
  uint32_t *cnt=calloc(1u<<24,4);
  #pragma omp parallel for schedule(static)
  for(int64_t q=0;q<(1ll<<32);q++){ uint32_t a,b,w; q12_derive((uint32_t)q,&a,&b,&w); if((w>>24)==0x80u) __atomic_fetch_add(&cnt[w&0xFFFFFFu],1u,__ATOMIC_RELAXED); }
  tab_off=malloc(((1u<<24)+1)*4); uint32_t s=0; for(uint32_t i=0;i<(1u<<24);i++){ tab_off[i]=s; s+=cnt[i]; } tab_off[1u<<24]=s;
  tab_val=malloc((size_t)s*4+4); memset(cnt,0,(1u<<24)*4);
  #pragma omp parallel for schedule(static)
  for(int64_t q=0;q<(1ll<<32);q++){ uint32_t a,b,w; q12_derive((uint32_t)q,&a,&b,&w); if((w>>24)==0x80u){ uint32_t sl=w&0xFFFFFFu; uint32_t p=__atomic_fetch_add(&cnt[sl],1u,__ATOMIC_RELAXED); tab_val[tab_off[sl]+p]=(uint32_t)q; } }
  free(cnt); fprintf(stderr,"Q12 table: %u entries (W13 top byte 0x80)\n",s); }
// ---------------- 3-block: y + RR(e - y, 9) = c ----------------
static uint64_t inv23;
static inline int solve_y(uint32_t e,uint32_t c,uint32_t *ys){
  int n=0; uint64_t base=subN(c%N,mulN(pw(23),e%N));
  for(int b1=0;b1<2;b1++) for(int b2=0;b2<2;b2++){
    uint64_t rhs=addN(subN(base,b1?pw(23):0),(uint64_t)b2); uint64_t y=mulN(rhs,inv23);
    for(int alt=0;alt<(y==0?2:1);alt++){ uint32_t yy=alt?ONES:(uint32_t)y;
      if((uint32_t)(yy+rr(e-yy,9))==c){ int dup=0; for(int k=0;k<n;k++) if(ys[k]==yy) dup=1; if(!dup) ys[n++]=yy; } } }
  return n; }
// ---------------- 5-block ----------------
static uint32_t KAP17, KAP21;
static inline uint32_t psi(uint32_t P){ return rl(rr(P+1u,9)+KAP17,17); }
// exact residuals; returns 0 if both equations hold
static inline int e5_exact(uint32_t P,uint32_t R,uint32_t al,uint32_t be,uint32_t c30p,uint32_t Q21,uint32_t*q6,uint32_t*q7,uint32_t*q20){
  uint32_t Q7=al+P-rr(0u-P,14); uint32_t Q6=R+psi(P);
  if((uint32_t)(rr(Q7-Q6,22)-R-c30p)!=0) return 1;
  uint32_t Q20=rl(P-R+be,5)-1u;
  if((uint32_t)(rr(Q21-Q20,9)-(P+KAP21-Q6-Q7))!=0) return 2;
  *q6=Q6;*q7=Q7;*q20=Q20; return 0; }
// linear model mod N
static inline void e5_lin(uint64_t P,uint64_t R,uint32_t al,uint32_t be,uint32_t c30p,uint32_t Q21,uint64_t*e1,uint64_t*e2){
  uint64_t Q7=subN(addN(al%N,P),mulN(pw(18),subN(0,P)));
  uint64_t ps=mulN(pw(17),addN(mulN(pw(23),addN(P,1)),KAP17%N));
  uint64_t Q6=addN(R,ps);
  *e1=subN(subN(mulN(pw(10),subN(Q7,Q6)),R),c30p%N);
  uint64_t Q20=subN(mulN(pw(5),addN(subN(P,R),be%N)),1);
  *e2=subN(mulN(pw(23),subN(Q21%N,Q20)),subN(subN(addN(P,KAP21%N),Q6),Q7)); }
static uint64_t M11,M12,M21,M22, Mi11,Mi12,Mi21,Mi22;   // coefficient matrix and inverse
#define KMAXN 4096
#define MAX5 64
static int NK[4]; static uint64_t DP_[4][KMAXN], DR_[4][KMAXN];
static void setup5(void){
  uint64_t a0,b0,a1,b1,a2,b2;
  e5_lin(0,0,0,0,0,0,&a0,&b0); e5_lin(1,0,0,0,0,0,&a1,&b1); e5_lin(0,1,0,0,0,0,&a2,&b2);
  M11=subN(a1,a0); M12=subN(a2,a0); M21=subN(b1,b0); M22=subN(b2,b0);
  uint64_t det=subN(mulN(M11,M22),mulN(M12,M21)); uint64_t di=invN(det);
  if(!di){ fprintf(stderr,"5-block det %08lx not invertible mod N\n",(unsigned long)det); exit(1); }
  Mi11=mulN(M22,di); Mi12=mulN(subN(0,M12),di); Mi21=mulN(subN(0,M21),di); Mi22=mulN(M11,di);
  fprintf(stderr,"5-block matrix [%08lx %08lx; %08lx %08lx] det=%08lx\n",(unsigned long)M11,(unsigned long)M12,(unsigned long)M21,(unsigned long)M22,(unsigned long)det); }
// planted instance: random P,R,alpha; c30p and beta derived so that (P,R) solves the block
static void plant(uint64_t*s,uint32_t Q21,uint32_t*P,uint32_t*R,uint32_t*al,uint32_t*be,uint32_t*c30p){
  *P=sm(s); *R=sm(s); *al=sm(s);
  uint32_t Q7=*al+*P-rr(0u-*P,14), Q6=*R+psi(*P);
  *c30p=rr(Q7-Q6,22)-*R;
  uint32_t Q20=Q21-rl(*P+KAP21-Q6-Q7,9);
  *be=rr(Q20+1u,5)-*P+*R; }
typedef struct { uint64_t key; long cnt; } hent;
static void noise_tables(int Kc,uint64_t seed){
  const int HS=1<<22; hent *h=malloc(sizeof(hent)*HS);
  for(int o=0;o<4;o++){ memset(h,0,sizeof(hent)*HS); uint64_t s=seed+o; long ns=2000000; int nd=0;
    for(long i=0;i<ns;i++){ uint32_t P,R,al,be,c; plant(&s,Q21OPT[o],&P,&R,&al,&be,&c); uint64_t e1,e2; e5_lin(P,R,al,be,c,Q21OPT[o],&e1,&e2);
      uint64_t nu1=subN(0,e1), nu2=subN(0,e2); uint64_t key=(nu1<<32)|nu2; uint64_t hh=(key*0x9E3779B97F4A7C15ull)>>42;
      while(h[hh].cnt && h[hh].key!=key) hh=(hh+1)&(HS-1); if(!h[hh].cnt){ h[hh].key=key; nd++; } h[hh].cnt++; }
    // top Kc
    int nk=0; long cov=0;
    while(nk<Kc){ long bc=0; int bi=-1; for(int i=0;i<HS;i++) if(h[i].cnt>bc){ bc=h[i].cnt; bi=i; } if(bi<0) break;
      uint64_t nu1=h[bi].key>>32, nu2=h[bi].key&N; uint64_t v1=subN(0,nu1), v2=subN(0,nu2);   // solve M x = -nu
      DP_[o][nk]=addN(mulN(Mi11,v1),mulN(Mi12,v2)); DR_[o][nk]=addN(mulN(Mi21,v1),mulN(Mi22,v2)); cov+=bc; h[bi].cnt=-bc; nk++; }
    NK[o]=nk; fprintf(stderr,"noise Q21=%08x: distinct=%d top%d coverage=%.4f\n",Q21OPT[o],nd,nk,(double)cov/ns); }
  free(h); }
static inline int solve5(int o,uint32_t al,uint32_t be,uint32_t c30p,uint32_t*Ps,uint32_t*Rs,uint32_t*q6,uint32_t*q7,uint32_t*q20){
  uint32_t Q21=Q21OPT[o]; uint64_t c1,c2; e5_lin(0,0,al,be,c30p,Q21,&c1,&c2);
  uint64_t v1=subN(0,c1), v2=subN(0,c2);
  uint64_t P0=addN(mulN(Mi11,v1),mulN(Mi12,v2)), R0=addN(mulN(Mi21,v1),mulN(Mi22,v2));
  int n=0;
  for(int k=0;k<NK[o];k++){ uint32_t P=(uint32_t)addN(P0,DP_[o][k]), R=(uint32_t)addN(R0,DR_[o][k]);
    uint32_t a6,a7,a20;
    if(e5_exact(P,R,al,be,c30p,Q21,&a6,&a7,&a20)==0){ int dup=0; for(int j=0;j<n;j++) if(Ps[j]==P&&Rs[j]==R) dup=1;
      if(!dup && n<MAX5){ Ps[n]=P; Rs[n]=R; q6[n]=a6; q7[n]=a7; q20[n]=a20; n++; } } }
  return n; }
// ---------------- pipeline ----------------
typedef struct { long early, s3, s5, hits, dbg_ok, dbg_bad; int max5; } stat_t;
static int DEBUG=0; static FILE *HITF;
static void process(int o,uint32_t X,uint32_t Q26,uint32_t s,uint32_t u,uint32_t Q12,stat_t*st){
  uint32_t Q21=Q21OPT[o], Q24=(uint32_t)(0u-Q21-K[25]-W14C);
  uint32_t Q14,Q11,W13; q12_derive(Q12,&Q14,&Q11,&W13);
  uint32_t Qm3=s-u, Q27=HA-u, Q28=HD-Qm3;
  uint32_t W1=1u-Q12-K[16];
  uint32_t G28=G(Q28,Q27,Q26); uint32_t e=HC-Q28;
  uint32_t al=rr(Q11+1u,22)-K[11]+Q14+K[18];
  st->early++;
  uint32_t nz=~X, g=0;
  do {
    uint32_t Q1=X+rl(W1+Qm3+K[1]+g,12);
    uint32_t c=rr(0u-Q1,17)-(Q1&X)-K[2]+Q24+G28+K[29];
    uint32_t ys[8]; int ny=solve_y(e,c,ys);
    for(int iy=0;iy<ny;iy++){ uint32_t y=ys[iy]; if((~X&y)!=g) continue;
      st->s3++;
      uint32_t Q29=HC-y, Q30=HB;
      uint32_t c30=rr(Q30-Q29,14)-Q26-G(Q29,Q28,Q27)-K[30];
      uint32_t c30p=c30-1u+K[7];
      uint32_t be=0u-Q1-K[5]+K[20]-1u;
      uint32_t Ps[MAX5],Rs[MAX5],q6[MAX5],q7[MAX5],q20[MAX5]; int n5=solve5(o,al,be,c30p,Ps,Rs,q6,q7,q20); if(n5>st->max5) st->max5=n5;
      for(int k=0;k<n5;k++){ uint32_t P=Ps[k],R=Rs[k],Q6=q6[k],Q7=q7[k],Q20=q20[k];
        st->s5++;
        uint32_t Q23=rl(rr(R+1u,7)-X-K[4]-1u+(Q20|Q21)+K[23],20)-1u;
        uint32_t W8=rr(Q27-Q26,20)-Q23-(Q26&Q24)-K[27];
        uint32_t Q8=Q7+rl(W8+R+F(Q7,Q6,R)+K[8],7);
        uint32_t lhs=rr(Q24-Q23,5)-Q20-((Q23&Q21)|~Q21)-K[24];
        uint32_t rhs=rr(0u-Q8,12)-R-F(Q8,Q7,Q6)-K[9];
        int hit=(lhs==rhs);
        if(hit || DEBUG){
          uint32_t Qx[35]; Qx[0]=u; Qx[1]=Qm3; Qx[2]=y; Qx[3]=0; Qx[4]=X; Qx[5]=Q1; Qx[6]=0; Qx[7]=ONES; Qx[8]=R; Qx[9]=R;
          Qx[10]=Q6; Qx[11]=Q7; Qx[12]=Q8; Qx[13]=0; Qx[14]=ONES; Qx[15]=Q11; Qx[16]=Q12; Qx[17]=ONES; Qx[18]=Q14; Qx[19]=ONES;
          Qx[20]=ONES; Qx[21]=P; Qx[22]=0; Qx[23]=ONES; Qx[24]=Q20; Qx[25]=Q21; Qx[26]=ONES; Qx[27]=Q23; Qx[28]=Q24; Qx[29]=Q24;
          Qx[30]=Q26; Qx[31]=Q27; Qx[32]=Q28; Qx[33]=Q29; Qx[34]=Q30;
          uint32_t W[16]; int bad=check_all(Qx,W);
          if(DEBUG){ if(bad==(hit?0:(1<<8))) st->dbg_ok++; else { st->dbg_bad++; if(st->dbg_bad<5) fprintf(stderr,"DEBUG mismatch bad=%07x hit=%d\n",bad,hit); } }
          if(hit){ uint32_t cv[4]={u,0u,y,Qm3}, h[4]; md5_31(cv,W,h); st->hits++;
            #pragma omp critical
            { fprintf(HITF,"HIT o=%d X=%08x bad=%07x fwd=%08x%08x%08x%08x CV(A,B,C,D)=%08x %08x %08x %08x W=",o,X,bad,h[0],h[1],h[2],h[3],cv[0],cv[1],cv[2],cv[3]);
              for(int i=0;i<16;i++) fprintf(HITF,"%08x ",W[i]); fprintf(HITF," Q=");
              for(int i=0;i<35;i++) fprintf(HITF,"%08x ",Qx[i]); fprintf(HITF,"\n"); fflush(HITF);
              fprintf(stderr,"*** HIT o=%d X=%08x bad=%07x fwd=%08x %08x %08x %08x\n",o,X,bad,h[0],h[1],h[2],h[3]); } } } } }
    g=(g-nz)&nz;
  } while(g!=0); }
static void run_pair(int o,uint32_t X,stat_t*tot,long ulimit){
  uint32_t Q21=Q21OPT[o], Q24=(uint32_t)(0u-Q21-K[25]-W14C);
  uint32_t Q26=Q24+rl(0u-2u-X-K[3]+Q24+K[26],14);
  uint32_t s=rr(X,7)-K[0]+K[19];
  long lim=ulimit>0?ulimit:(1l<<32);
  stat_t acc={0};
  #pragma omp parallel
  { stat_t st={0};
    #pragma omp for schedule(dynamic,1)
    for(long blk=0;blk<(lim>>16);blk++){
      uint32_t T[1024];
      for(uint32_t sub=0;sub<(1u<<16);sub+=1024){
        uint32_t u0=(uint32_t)((blk<<16)+sub);
        for(uint32_t i=0;i<1024;i++){ uint32_t u=u0+i; uint32_t Q27=HA-u, Q28=HD-(s-u);
          T[i]=rr(Q28-Q27,5)-Q24-((Q27&Q24)|(Q26&~Q24))-K[28]; }
        for(uint32_t i=0;i<1024;i++) if((T[i]>>24)==0x80u){ uint32_t sl=T[i]&0xFFFFFFu;
          for(uint32_t j=tab_off[sl];j<tab_off[sl+1];j++) process(o,X,Q26,s,u0+i,tab_val[j],&st); } } }
    #pragma omp critical
    { acc.early+=st.early; acc.s3+=st.s3; acc.s5+=st.s5; acc.hits+=st.hits; acc.dbg_ok+=st.dbg_ok; acc.dbg_bad+=st.dbg_bad; if(st.max5>acc.max5) acc.max5=st.max5; } }
  tot->early+=acc.early; tot->s3+=acc.s3; tot->s5+=acc.s5; tot->hits+=acc.hits; tot->dbg_ok+=acc.dbg_ok; tot->dbg_bad+=acc.dbg_bad; if(acc.max5>tot->max5) tot->max5=acc.max5; }
static void init(void){
  for(int i=0;i<64;i++) K[i]=(uint32_t)(fabs(sin(i+1.0))*4294967296.0);
  for(int o=0;o<4;o++) if((uint32_t)(rr(~Q21OPT[o],14)-Q21OPT[o]-K[22])!=0){ fprintf(stderr,"bad Q21 option\n"); exit(1); }
  KAP17=1u-K[17]+K[6]; KAP21=K[21]-K[10]-2u;
  inv23=invN(subN(1,pw(23))); if(!inv23){ fprintf(stderr,"1-2^23 not invertible\n"); exit(1); }
  setup5(); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
int main(int argc,char**argv){
  if(argc<3){ fprintf(stderr,"usage: j31 test <seed> | j31 run <seed> <zmax> <maxpairs> <K> [firstpair]\n"); return 2; }
  if(getenv("J31_H")){ const char*h=getenv("J31_H"); uint32_t w[4]; for(int i=0;i<4;i++){ unsigned b[4]; for(int j=0;j<4;j++) sscanf(h+8*i+2*j,"%2x",&b[j]); w[i]=b[0]|(b[1]<<8)|(b[2]<<16)|((uint32_t)b[3]<<24); }
    HA=w[0]; HB=w[1]; HC=w[2]; HD=w[3]; }
  fprintf(stderr,"target words A=%08x B=%08x C=%08x D=%08x\n",HA,HB,HC,HD);
  init(); uint64_t seed=strtoull(argv[2],0,10); HITF=stdout;
  if(!strcmp(argv[1],"witness")){ int o=atoi(argv[2]); uint32_t X=strtoul(argv[3],0,16), u=strtoul(argv[4],0,16), Q12=strtoul(argv[5],0,16);
    noise_tables(256,seed+1); uint32_t Q21=Q21OPT[o], Q24=(uint32_t)(0u-Q21-K[25]-W14C); uint32_t Q26=Q24+rl(0u-2u-X-K[3]+Q24+K[26],14); uint32_t s=rr(X,7)-K[0]+K[19];
    stat_t st={0}; DEBUG=1; process(o,X,Q26,s,u,Q12,&st); fprintf(stderr,"witness: early=%ld s3=%ld s5=%ld hits=%ld dbg_ok=%ld dbg_bad=%ld\n",st.early,st.s3,st.s5,st.hits,st.dbg_ok,st.dbg_bad); return st.hits>0?0:1; }
  if(!strcmp(argv[1],"test")){
    noise_tables(256,seed);
    // 5-block planted recovery
    for(int o=0;o<4;o++){ uint64_t s=seed*7+o; int found=0, tot=20000;
      for(int i=0;i<tot;i++){ uint32_t P,R,al,be,c; plant(&s,Q21OPT[o],&P,&R,&al,&be,&c); uint32_t Ps[MAX5],Rs[MAX5],a[MAX5],b[MAX5],d[MAX5]; int n=solve5(o,al,be,c,Ps,Rs,a,b,d);
        for(int k=0;k<n;k++) if(Ps[k]==P&&Rs[k]==R){ found++; break; } }
      fprintf(stderr,"planted 5-block recovery o=%d: %d/%d\n",o,found,tot); }
    // 3-block y-solver vs brute force on random instances (restricted: check completeness by planting)
    { uint64_t s=seed*13; int ok=0,tot=100000; for(int i=0;i<tot;i++){ uint32_t y=sm(&s), e=sm(&s); uint32_t c=y+rr(e-y,9); uint32_t ys[8]; int n=solve_y(e,c,ys); for(int k=0;k<n;k++) if(ys[k]==y){ ok++; break; } }
      fprintf(stderr,"planted y-solver recovery: %d/%d\n",ok,tot); }
    // pipeline with full equation check on a partial u range
    build_table(); DEBUG=1; stat_t st={0}; double t0=now();
    run_pair(0,ONES,&st,1l<<28);
    fprintf(stderr,"debug pipeline (o=0,X=~0,u<2^28): early=%ld s3=%ld s5=%ld hits=%ld dbg_ok=%ld dbg_bad=%ld max5=%d  %.1fs\n",st.early,st.s3,st.s5,st.hits,st.dbg_ok,st.dbg_bad,st.max5,now()-t0);
    return 0; }
  if(!strcmp(argv[1],"run")){
    int zmax=atoi(argv[3]); long maxpairs=atol(argv[4]); int Kc=atoi(argv[5]); long first=argc>6?atol(argv[6]):0;
    noise_tables(Kc,seed); double t0=now(); build_table(); fprintf(stderr,"table built in %.1fs\n",now()-t0);
    // X list: zero-count 0..zmax
    static uint32_t Xs[1<<16]; int nx=0; Xs[nx++]=ONES;
    if(zmax>=1) for(int i=0;i<32;i++) Xs[nx++]=~(1u<<i);
    if(zmax>=2) for(int i=0;i<32;i++) for(int j=i+1;j<32;j++) Xs[nx++]=~((1u<<i)|(1u<<j));
    if(zmax>=3) for(int i=0;i<32;i++) for(int j=i+1;j<32;j++) for(int k=j+1;k<32;k++) Xs[nx++]=~((1u<<i)|(1u<<j)|(1u<<k));
    stat_t tot={0}; long pair=0;
    for(int ix=0;ix<nx;ix++) for(int o=0;o<4;o++){ if(pair<first){ pair++; continue; } if(pair>=first+maxpairs) goto done;
      if(getenv("STOP1") && tot.hits>0) goto done;
      double t1=now(); run_pair(o,Xs[ix],&tot,0);
      fprintf(stderr,"pair %ld (X=%08x o=%d): %.1fs  total early=%ld s3=%ld s5=%ld hits=%ld  elapsed %.0fs\n",pair,Xs[ix],o,now()-t1,tot.early,tot.s3,tot.s5,tot.hits,now()-t0);
      pair++; }
    done:
    fprintf(stderr,"done pairs=%ld early=%ld s3=%ld s5=%ld hits=%ld time=%.0fs\n",pair-first,tot.early,tot.s3,tot.s5,tot.hits,now()-t0);
    return 0; }
  return 2; }
