// padm9.c (2026-09-25, after N31/z31) = padm8.c + GUESSMODE: every mux records the roles of its inputs; in ABSMODE+GUESSMODE a mux
// whose block inputs can be made linear by guessing few bits of a sparse OUTER mask costs GUESS1 (default 7.2: selector in the block,
// data inputs outer; or one data input in the block, selector outer; or an OR/AND/XOR form with one block input) or GUESS2 (default
// 10.3: selector outer, both data inputs in the block). Selector plus data input in the block stays absorbed (13.3). Values from the
// measured z31 trade-off (outer prefilter vs guesses, c_outer/c_scan ~ 2^-5.4); additive per mux (first screening, hand check needed).
// padm8.c (2026-09-25, maintainer: "schnellere Wege bei N29") = padm7.c + LINCONE (+ LIN2: constant-mask muxes in the cone cost their exact mask bits): an inner word v whose whole cone (all blocks
// depending on v, plus the check) contains no mux touching a cone variable makes the check linear mod 2^32-1 in the cone
// variables (up to carry noise); then the check is solved directly per outer instance instead of 2^32 inner trials:
// inner cost ~ log2(cone work) + NOISEBITS (default 6) instead of 32 + log2(cone work).
// padm7.c (2026-09-24, maintainer: "löse die Lücken im Werkzeug") = padm6.c + (1) constant propagation: single-unknown equations are
// solved exactly (directly invertible forms algebraically, else 2^32 enumeration); <= 8 solutions -> the unknown becomes a
// (multi-)constant, equations are re-checked (fully determined ones must hold for some combination); (2) M13 = 0x80xxxxxx checked
// via window 13 AND window 28 (C28's round-2 side); (3) round-3 XOR with one unknown and constant part 0/~0 is linear (fork 5);
// (4) ABSMODE: a mux with exactly one block unknown and design-time constant other inputs costs exactly
// g(v) = (v & M) ^ D, M = g(0)^g(~0), D = g(0): cost min(wt M, 32 - wt M + min(wt(D&M), wt(M&~D))), M = ~0: min(wt D, 32 - wt D);
// (5) persistent cache of enumerations (SOLVCACHE file, default solvcache7.txt). Gaps found by forks 4 and 5 (ideen/).
// padm6.c (2026-09-24, after maintainer "mach") = padm5.c + SOLVCHECK: every equation that after the bindings has a single
// unknown and otherwise constants is checked exactly for solvability (2^32 enumeration, cached); PAD: the fixed 0x80 top byte of
// M13 = w13 is enforced (constant w13 with a wrong top byte = invalid design; otherwise +8 bits in ABSMODE); PADLEN = message length
// (default 119, P = 8*PADLEN). Reason: padm5 produced a formally 1-FATAL design whose C26 had no solution (runs16).
// padm5.c (2026-09-24 17:10 UTC) = padm4.c (local copy below) + ABSMODE: realistic log2 cost per hit with "absorption"
// (E287 N34: an unlinearizable mux is assumed linear, F=z / G=y, and checked afterwards, P = (3/4)^32 = 2^-13.3 for random
// inputs); every full mux inside a multi-equation block costs 13.3 bit (XOR of 3 block words 26.6), constant masks their
// width, a size-1 block is free if its pivot occurs only inside the mux (bitwise inversion), linear blocks cost
// 2^(1.5*size) work (carry noise mod 2^32-1), non-invertible single pivots 2^4; penalty if 32*free words < score.
// Annealer also proposes TF (Q_r = Q_{r+1}) without TB/TF cycles and never TF onto Q_NS.
// LOCAL COPY for md5_padded_n33_design_20260924: changes = TGTS env (target state A B C D); FIXIVMASK (partially free
// chaining value in FREEIV mode); annealer never rebinds CO words; PADWORDS (which padding words are fixed);
// link equations with two fixed sides are dropped (fix 2026-09-24 17:00, runs5 were invalid without it).
// padm4.c — padm3.c extended to round 4 (I = y ^ (x | ~z), g = 7t mod 16), N up to 64 in fixed-IV mode,
// equation masks 64 bit (2026-09-24). PAIR4=1/2/3 pairs round-4 windows with the round-1/2/3 window of the same word.
// padm3.c — padm.c with round-3 steps (H = x^y^z, g=(3t+5) mod 16), N up to 40 (2026-09-24).
// padm.c — general Q-parametrization design search for reduced MD5 (Discovery 2026-09-23).
// Options: N steps (29..32), padding (W14, W15 fixed -> equations of windows 14/15 and 25/22 split),
// free IV with feed-forward link (two-block: block-2 IV free, target regs = H - IV), bindings
// Z/O/TB/XE, cut of constant-mask muxes (CUTG=maxbits). DM block decomposition with mux scoring as in
// n32_mitm_filter_20260923/code/blockdm3x.c (FATAL = mux with >= 2 block inputs, cond = 1 block input).
// Usage: padm N pad freeiv BMAX cfg "Q5=Z Q9=Z ..."   |   padm N pad freeiv BMAX scan n seed maxbind
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef uint64_t M64;
enum { V=0, Z=1, O=2, TB=3, TF=4, XE=5, CO=6 };
static int NS=31, PAD=1, FREEIV=0, BMAX=6;
static int typ[72]; static uint32_t cval[72];
static const int XPART[40]={0};
#define IDX(r) ((r)+4)
static const uint32_t IVW[4]={0x67452301,0x10325476,0x98BADCFE,0xEFCDAB89}; // Q-4..Q-1 (A,D,C,B)
static uint32_t TGT[4];   // target regs Q_{NS-4}..Q_{NS-1}
typedef struct { int isv; int v; uint32_t c; } sym_t;
static sym_t sym_r(int r,int dp){ sym_t s; int i=IDX(r); int t=typ[i]; if(dp>80){ fprintf(stderr,"sym cycle\n"); exit(3); }
  if(t==V){ s.isv=1; s.v=i; return s; } if(t==Z){ s.isv=0; s.c=0; return s; } if(t==O){ s.isv=0; s.c=0xFFFFFFFFu; return s; }
  if(t==CO){ s.isv=0; s.c=cval[i]; return s; } if(t==TB){ if(r-1<-4){ s.isv=1; s.v=i; return s; } return sym_r(r-1,dp+1); } if(t==TF) return sym_r(r+1,dp+1); s.isv=0; s.c=0; return s; }
static sym_t sym(int r){ return sym_r(r,0); }
static int seq(sym_t a,sym_t b){ return a.isv==b.isv && (a.isv? a.v==b.v : a.c==b.c); }
static int gfun(int t){ return t<16?t:(t<32?(5*t+1)%16:(t<48?(3*t+5)%16:(7*t)%16)); }
#define NEQ 52
typedef struct { M64 vars, other, addany; M64 rot[2]; int nrot; int coef[64]; int nmux; M64 muxv[4]; int muxkind[4]; int muxw[4]; int iscut[4]; int muxx[4]; char name[8]; int kind, wt, wp; uint32_t rhs; int mxwin[4]; int mform[4], msel[4], md1[4], md0[4]; } eq_t;
static eq_t E[NEQ]; static int NE; static int CUTBITS;
static int SIDE;
static void add_window(eq_t*e,int w){
  sym_t a=sym(w-4), z=sym(w-3), y=sym(w-2), x=sym(w-1), ee=sym(w);
  if(!seq(ee,x)){ M64 m=0; if(ee.isv) m|=1ull<<ee.v; if(x.isv) m|=1ull<<x.v; if(m){ e->rot[e->nrot++]=m; e->vars|=m; e->other|=m; } }
  if(a.isv){ e->addany|=1ull<<a.v; e->vars|=1ull<<a.v; e->coef[a.v]+=SIDE; }
  if(w>=48){ // round 4: I(x,y,z) = y ^ (x | ~z) with x=Q_{w-1}, y=Q_{w-2}, z=Q_{w-3}
    int okind; int ov=-1, ov2=-1;   // OR term o = x | ~z: 0 const, 1 single var linear (x or ~z), 2 single var masked, 3 two vars
    if(!x.isv && !z.isv) okind=0;
    else if(x.isv && z.isv){ if(x.v==z.v) okind=0; else { okind=3; ov=x.v; ov2=z.v; } }
    else if(x.isv){ if(z.c==0xFFFFFFFFu){ okind=1; ov=x.v; } else if(z.c==0) okind=0; else { okind=2; ov=x.v; } }
    else { if(x.c==0){ okind=1; ov=z.v; } else if(x.c==0xFFFFFFFFu) okind=0; else { okind=2; ov=z.v; } }
    M64 S=0; int single=-1;
    if(okind==0){ if(!y.isv) return; single=y.v; S=1ull<<y.v; }
    else if(okind==1){ if(!y.isv){ single=ov; S=1ull<<ov; } else if(y.v==ov) return; else S=(1ull<<ov)|(1ull<<y.v); }
    else { S=1ull<<ov; if(okind==3) S|=1ull<<ov2; if(y.isv) S|=1ull<<y.v; }
    if(single>=0){ e->addany|=1ull<<single; e->vars|=1ull<<single; e->coef[single]+=SIDE; }
    { int k=e->nmux++; e->muxv[k]=S; e->muxkind[k]=2; e->muxw[k]=32; e->iscut[k]=0; e->vars|=S; e->other|=S; e->mform[k]=3; }
    return; }
  if(w>=32){ // round 3: H = x ^ y ^ z ; equal variables cancel pairwise, constants fold
    int vs[3]; int nv=0; sym_t ops[3]={x,y,z};
    for(int k=0;k<3;k++) if(ops[k].isv){ int f=-1; for(int j=0;j<nv;j++) if(vs[j]==ops[k].v) f=j; if(f>=0){ vs[f]=vs[--nv]; } else vs[nv++]=ops[k].v; }
    if(nv==0) return;
    M64 m=0; for(int j=0;j<nv;j++) m|=1ull<<vs[j];
    { uint32_t cx=0; for(int k=0;k<3;k++) if(!ops[k].isv) cx^=ops[k].c;   /* padm7 (fork 5): v^0 = v, v^~0 = -1-v are linear */
      if(nv==1 && (cx==0u || cx==0xFFFFFFFFu)){ e->addany|=m; e->vars|=m; e->coef[vs[0]] += (cx==0u)? SIDE : -SIDE; return; } }
    if(nv==1){ e->addany|=m; e->vars|=m; e->coef[vs[0]]+=SIDE; }      // v ^ c: invertible as a pivot
    { int k=e->nmux++; e->muxv[k]=m; e->muxkind[k]=2; e->muxw[k]=32; e->iscut[k]=0; e->muxx[k]=1; e->vars|=m; e->other|=m; e->mform[k]=2; }
    return; }
  sym_t sel,d1,d0; if(w<16){sel=x;d1=y;d0=z;} else {sel=z;d1=x;d0=y;}
  if(seq(d1,d0)){ if(d1.isv){ e->addany|=1ull<<d1.v; e->vars|=1ull<<d1.v; e->coef[d1.v]+=SIDE; } return; }
  // selector equal to a data input: F(x,x,z) = x|z ; mux(x, y, x) = x&y  (same for G with selector z)
  if(sel.isv && ((d1.isv && d1.v==sel.v) || (d0.isv && d0.v==sel.v))){
    int orform = (d1.isv && d1.v==sel.v); sym_t o = orform? d0 : d1;   // x|o  or  x&o
    if(!o.isv){ uint32_t c=o.c;
      if(orform){ if(c==0xFFFFFFFFu) return; if(c==0){ e->addany|=1ull<<sel.v; e->vars|=1ull<<sel.v; e->coef[sel.v]+=SIDE; e->other|=1ull<<sel.v; return; }
        int wb=32-__builtin_popcount(c); int k=e->nmux++; e->muxv[k]=1ull<<sel.v; e->muxkind[k]=1; e->muxw[k]=wb; e->iscut[k]=0; e->vars|=1ull<<sel.v; e->other|=1ull<<sel.v; return; }
      else { if(c==0) return; if(c==0xFFFFFFFFu){ e->addany|=1ull<<sel.v; e->vars|=1ull<<sel.v; e->coef[sel.v]+=SIDE; e->other|=1ull<<sel.v; return; }
        int wb=__builtin_popcount(c); int k=e->nmux++; e->muxv[k]=1ull<<sel.v; e->muxkind[k]=1; e->muxw[k]=wb; e->iscut[k]=0; e->vars|=1ull<<sel.v; e->other|=1ull<<sel.v; return; } }
    M64 m=(1ull<<sel.v)|(1ull<<o.v); int k=e->nmux++; e->muxv[k]=m; e->muxkind[k]=2; e->muxw[k]=32; e->iscut[k]=0; e->vars|=m; e->other|=m; e->mform[k]=1; e->msel[k]=sel.v; e->md1[k]=o.v; e->md0[k]=-1; return; }
  if(!sel.isv){
    if(sel.c==0xFFFFFFFFu){ if(d1.isv){ e->addany|=1ull<<d1.v; e->vars|=1ull<<d1.v; e->coef[d1.v]+=SIDE; } return; }
    if(sel.c==0){ if(d0.isv){ e->addany|=1ull<<d0.v; e->vars|=1ull<<d0.v; e->coef[d0.v]+=SIDE; } return; }
    M64 m=0; int wb=0; if(d1.isv){ m|=1ull<<d1.v; wb+=__builtin_popcount(sel.c);} if(d0.isv){ m|=1ull<<d0.v; wb+=32-__builtin_popcount(sel.c);}
    if(m){ int k=e->nmux++; e->muxv[k]=m; e->muxkind[k]=1; e->muxw[k]=wb; e->iscut[k]=0; e->vars|=m; e->other|=m; } return; }
  if(!d1.isv && !d0.isv){ int wb=__builtin_popcount(d1.c^d0.c);
    if(wb==32){ e->addany|=1ull<<sel.v; e->vars|=1ull<<sel.v; e->other|=1ull<<sel.v; return; }   // pass-through (x or ~x)
    if(getenv("CUTG") && wb>0 && wb<=atoi(getenv("CUTG"))){ CUTBITS+=wb; return; }             // cut: masked bits guessed
    int k=e->nmux++; e->muxv[k]=1ull<<sel.v; e->muxkind[k]=1; e->muxw[k]=wb; e->iscut[k]=0; e->vars|=1ull<<sel.v; e->other|=1ull<<sel.v; return; }
  M64 m=1ull<<sel.v; if(d1.isv) m|=1ull<<d1.v; if(d0.isv) m|=1ull<<d0.v;
  int k=e->nmux++; e->muxv[k]=m; e->muxkind[k]=2; e->muxw[k]=32; e->iscut[k]=0; e->vars|=m; e->other|=m;
  e->mform[k]=0; e->msel[k]=sel.v; e->md1[k]=d1.isv?d1.v:-1; e->md0[k]=d0.isv?d0.v:-1; }
/* padm9 GUESSMODE: cost of a full mux in a block with unknown set U (see header) */
static double GUESS1=7.2, GUESS2=10.3; static int GUESSMODE=0;
static double gcost9(const eq_t*e,int m,M64 U,char*tag){
  int nd=__builtin_popcountll(e->muxv[m]&U);
  if(e->mform[m]==0){ int sv=e->msel[m], a=e->md1[m], b=e->md0[m];
    int sU=(U>>sv)&1, aU= a>=0 && ((U>>a)&1), bU= b>=0 && ((U>>b)&1);
    if(sU){ if(!aU && !bU){ *tag='s'; return GUESS1; } *tag='F'; return 13.3; }
    if(aU && bU){ *tag='d'; return GUESS2; } *tag='g'; return GUESS1; }
  if(e->mform[m]==1){ if(nd>=2){ *tag='F'; return 13.3; } *tag='o'; return GUESS1; }
  if(e->mform[m]==2){ int nv=__builtin_popcountll(e->muxv[m]); if(nd>=3){ *tag='X'; return 26.6; } if(nd==2){ *tag='F'; return 13.3; }
    if(nv>=2){ *tag='x'; return GUESS1; } *tag='F'; return 13.3; }
  *tag='F'; return (e->muxx[m]&&nd>=3)?26.6:13.3; }
static void finish(eq_t*e){ for(int v=0;v<64;v++) if((e->addany>>v&1) && e->coef[v]==0 && !(e->other>>v&1)){ e->vars&=~(1ull<<v); e->addany&=~(1ull<<v); } }
/* ---- padm6: numeric windows for the exact checks ---- */
static const int SH6[64]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22,5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20,
  4,11,16,23,4,11,16,23,4,11,16,23,4,11,16,23,6,10,15,21,6,10,15,21,6,10,15,21,6,10,15,21};
static uint32_t K6[64]; static int k6init=0;
static void k6(void){ if(k6init) return; for(int i=0;i<64;i++) K6[i]=(uint32_t)(fabs(sin((double)(i+1)))*4294967296.0); k6init=1; }
static inline uint32_t rr6(uint32_t x,int s){ return (x>>s)|(x<<(32-s)); }
static uint32_t FILL6=0;   /* value for unknowns that the symbolic model has eliminated from the equation (must not matter) */
static int regval6(int r,int vi,uint32_t vv,uint32_t*out){ sym_t q=sym(r); if(q.isv){ *out = (q.v==vi) ? vv : FILL6 ^ (uint32_t)(q.v*0x9E3779B9u); return 1; } *out=q.c; return 1; }
static int evalw6(int t,int vi,uint32_t vv,uint32_t*w){ uint32_t a,x,y,z,e; if(!regval6(t-4,vi,vv,&a)||!regval6(t-3,vi,vv,&z)||!regval6(t-2,vi,vv,&y)||!regval6(t-1,vi,vv,&x)||!regval6(t,vi,vv,&e)) return 0;
  uint32_t f; if(t<16) f=(x&y)|(~x&z); else if(t<32) f=(x&z)|(y&~z); else if(t<48) f=x^y^z; else f=y^(x|~z);
  *w=rr6(e-x,SH6[t])-a-f-K6[t]; return 1; }
typedef struct { uint64_t key; int res; } sc6_t; static sc6_t SC6[1<<14];
static uint64_t symkey6(int r,int vi){ sym_t q=sym(r); if(q.isv) return q.v==vi? 0x1ull<<40 : 0x2ull<<40; return (uint64_t)q.c; }
static long SOLV_ENUMS=0, SOLV_FAIL=0; static int SOLVTH6=4;
static int solvable6(int i){ /* 1 if equation i (single unknown, rest constants) has a solution, 0 if none; -1 if not applicable */
  eq_t*e=&E[i]; if(e->kind==2) return 1; if(__builtin_popcountll(e->vars)!=1) return -1; int vi=__builtin_ctzll(e->vars);
  int nrot=0; for(int r=0;r<e->nrot;r++) if(e->rot[r]>>vi&1) nrot++; int inmux=0; for(int m=0;m<e->nmux;m++) if(e->muxv[m]>>vi&1) inmux=1;
  int adda=(e->addany>>vi)&1 && e->coef[vi]; int addo=adda && (e->coef[vi]&1);
  if(!inmux && ((nrot==1 && !adda) || (nrot==0 && addo))) return 1;   /* directly invertible */
  k6(); uint64_t key=0xcbf29ce484222325ull; int ws[2]={e->wt,e->wp};
  key=(key^(uint64_t)(e->kind*977+e->wt*31+e->wp+7))*0x100000001b3ull; key=(key^e->rhs)*0x100000001b3ull;
  for(int k=0;k<2;k++) if(ws[k]>=0) for(int r=ws[k]-4;r<=ws[k];r++) key=(key^symkey6(r,vi)^(uint64_t)(r+100)*0x9E37u)*0x100000001b3ull;
  int h=(int)(key&((1<<14)-1)); for(int pr=0;pr<(1<<14);pr++){ int j=(h+pr)&((1<<14)-1); if(SC6[j].key==key) return SC6[j].res; if(SC6[j].key==0) break; }
  /* independence of eliminated unknowns: difference must not change with the filler values */
  for(int tr=0;tr<16;tr++){ uint32_t v=(uint32_t)(tr*0x3C6EF372u+12345u), d[2];
    for(int f=0;f<2;f++){ FILL6 = f? 0xDEADBEEFu^(uint32_t)(tr*77u) : 0x13572468u; uint32_t w1,w2=0; evalw6(e->wt,vi,v,&w1); if(e->kind==0) evalw6(e->wp,vi,v,&w2); else w2=e->rhs; d[f]=w1-w2; }
    if(d[0]!=d[1]){ FILL6=0; return -1; } }
  FILL6=0; int res=0; SOLV_ENUMS++;
  /* precompute the two windows: per register either the unknown (flag 1) or a constant */
  int nw = (e->kind==0)?2:1; int isv_[2][5]; uint32_t cv_[2][5]; int tt_[2]={e->wt,e->wp};
  for(int k=0;k<nw;k++) for(int j=0;j<5;j++){ int r=tt_[k]-4+j; sym_t q=sym(r); if(q.isv && q.v==vi){ isv_[k][j]=1; cv_[k][j]=0; } else { isv_[k][j]=0; cv_[k][j]= q.isv ? (0u ^ (uint32_t)(q.v*0x9E3779B9u)) : q.c; } }
  int found=0;
  #pragma omp parallel for schedule(dynamic) reduction(|:found) num_threads(SOLVTH6)
  for(long long blk=0; blk<256; blk++){ if(found) continue; uint64_t lo=(uint64_t)blk<<24, hi=lo+(1ull<<24);
    for(uint64_t vv=lo; vv<hi; vv++){ uint32_t v=(uint32_t)vv, wv[2]={0,0};
      for(int k=0;k<nw;k++){ uint32_t R[5]; for(int j=0;j<5;j++) R[j]= isv_[k][j]? v : cv_[k][j];
        uint32_t a=R[0], z=R[1], y=R[2], x=R[3], ee=R[4]; int t=tt_[k]; uint32_t f;
        if(t<16) f=(x&y)|(~x&z); else if(t<32) f=(x&z)|(y&~z); else if(t<48) f=x^y^z; else f=y^(x|~z);
        wv[k]=rr6(ee-x,SH6[t])-a-f-K6[t]; }
      uint32_t rhs2 = (e->kind==0)? wv[1] : e->rhs; if(wv[0]==rhs2){ found=1; break; } } }
  res=found;
  if(!res) SOLV_FAIL++;
  for(int pr=0;pr<(1<<14);pr++){ int j=(h+pr)&((1<<14)-1); if(SC6[j].key==0){ SC6[j].key=key; SC6[j].res=res; break; } }
  return res; }
static int m13_state6(void){ /* PAD: -1 = w13 constant with wrong top byte (invalid), 0 = constant and ok, 1 = depends on unknowns (8-bit condition) */
  if(!PAD) return 0; k6(); uint32_t w0=0; for(int f=0;f<4;f++){ FILL6=0x9E3779B9u*(uint32_t)(f+1); uint32_t w; evalw6(13,-99,0,&w); if(f==0) w0=w; else if(w!=w0){ FILL6=0; return 1; } }
  FILL6=0; return ((w0>>24)==0x80u)?0:-1; }
static char g_invalid[64];

/* ---- padm7: constant propagation with exact single-unknown solving ---- */
#define MAXC7 8
static int kn7[64]; static uint32_t kv7[64][MAXC7]; static uint32_t cur7[64]; static int curset7[64];
static uint32_t fill7=0; static int solved7[NEQ]; static long SCANS7=0, CACHEHIT7=0;
static inline uint32_t rl7(uint32_t x,int s){ return (x<<s)|(x>>(32-s)); }
static uint32_t val7(int r,int vi,uint32_t vv){ sym_t q=sym(r); if(!q.isv) return q.c; if(q.v==vi) return vv; if(curset7[q.v]) return cur7[q.v];
  return fill7 ^ (uint32_t)(q.v*0x9E3779B9u); }
typedef struct { int kind, nw; int t[2]; int isv[2][5]; uint32_t c[2][5]; uint32_t rhs; } pre7_t;
static void mkpre7(int i,int vi,pre7_t*p){ eq_t*e=&E[i]; memset(p,0,sizeof *p); p->kind=e->kind; p->rhs=e->rhs;
  if(e->kind==2){ int rr[2]={e->wt,e->wp}; for(int j=0;j<2;j++){ sym_t q=sym(rr[j]); p->isv[0][j]=(q.isv && q.v==vi); p->c[0][j]= p->isv[0][j]?0:val7(rr[j],-99,0); } return; }
  p->nw=(e->kind==0)?2:1; p->t[0]=e->wt; p->t[1]=e->wp;
  for(int k=0;k<p->nw;k++) for(int j=0;j<5;j++){ int r=p->t[k]-4+j; sym_t q=sym(r); p->isv[k][j]=(q.isv && q.v==vi); p->c[k][j]= p->isv[k][j]?0:val7(r,-99,0); } }
static inline uint32_t evpre7(const pre7_t*p,uint32_t v){
  if(p->kind==2){ uint32_t a=p->isv[0][0]?v:p->c[0][0], b=p->isv[0][1]?v:p->c[0][1]; return a+b-p->rhs; }
  uint32_t w[2]={0,0};
  for(int k=0;k<p->nw;k++){ uint32_t R[5]; for(int j=0;j<5;j++) R[j]=p->isv[k][j]?v:p->c[k][j];
    uint32_t a=R[0],z=R[1],y=R[2],x=R[3],e=R[4]; int t=p->t[k]; uint32_t f;
    if(t<16) f=(x&y)|(~x&z); else if(t<32) f=(x&z)|(y&~z); else if(t<48) f=x^y^z; else f=y^(x|~z);
    w[k]=rr6(e-x,SH6[t])-a-f-K6[t]; }
  return (p->kind==0)? w[0]-w[1] : w[0]-p->rhs; }
/* cache (memory + optional file) */
typedef struct { uint64_t key; int n; uint32_t s[MAXC7+1]; } c7_t; static c7_t C7[1<<14]; static int c7loaded=0;
static const char* c7file(void){ return getenv("SOLVCACHE")?getenv("SOLVCACHE"):"solvcache7.txt"; }
static void c7put(uint64_t key,int n,const uint32_t*sol,int save){ int h=(int)(key&((1<<14)-1));
  for(int pr=0;pr<(1<<14);pr++){ int j=(h+pr)&((1<<14)-1); if(C7[j].key==0||C7[j].key==key){ C7[j].key=key; C7[j].n=n; for(int k=0;k<n && k<=MAXC7;k++) C7[j].s[k]=sol[k]; break; } }
  if(save){ FILE*f=fopen(c7file(),"a"); if(f){ fprintf(f,"%016llx %d",(unsigned long long)key,n); for(int k=0;k<n && k<=MAXC7;k++) fprintf(f," %08x",sol[k]); fprintf(f,"\n"); fclose(f); } } }
static void c7load(void){ if(c7loaded) return; c7loaded=1; FILE*f=fopen(c7file(),"r"); if(!f) return; char line[512];
  while(fgets(line,sizeof line,f)){ unsigned long long k; int n; int off=0; if(sscanf(line,"%llx %d%n",&k,&n,&off)<2) continue; uint32_t sol[MAXC7+1]; char*q=line+off;
    for(int j=0;j<n && j<=MAXC7;j++){ unsigned x; int o2=0; if(sscanf(q," %x%n",&x,&o2)<1) break; sol[j]=x; q+=o2; } c7put(k,n,sol,0); } fclose(f); }
static int c7get(uint64_t key,uint32_t*sol){ c7load(); int h=(int)(key&((1<<14)-1));
  for(int pr=0;pr<(1<<14);pr++){ int j=(h+pr)&((1<<14)-1); if(C7[j].key==key){ for(int k=0;k<C7[j].n && k<=MAXC7;k++) sol[k]=C7[j].s[k]; return C7[j].n; } if(C7[j].key==0) return -1; } return -1; }
static uint64_t prekey7(const pre7_t*p){ uint64_t k=0xcbf29ce484222325ull; const unsigned char*b=(const unsigned char*)p; for(size_t i=0;i<sizeof *p;i++){ k^=b[i]; k*=0x100000001b3ull; } return k?k:1; }
/* solutions of equation i in the single unknown vi (other variables: constants / current combination / eliminated).
   returns number of solutions (<= maxout, or maxout+1 = "more"), -1 = undecided (dependence on eliminated unknowns or scan budget) */
static int solve1_7(int i,int vi,uint32_t*out,int maxout,int*scans,int maxscan){
  eq_t*e=&E[i]; pre7_t p;
  for(int tr=0;tr<8;tr++){ uint32_t v=(uint32_t)(tr*0x3C6EF372u+12345u), d0, d1;
    fill7=0x13572468u; mkpre7(i,vi,&p); d0=evpre7(&p,v); fill7=0xDEADBEEFu^(uint32_t)(tr*77u); mkpre7(i,vi,&p); d1=evpre7(&p,v);
    if(d0!=d1){ fill7=0; return -1; } }
  fill7=0; mkpre7(i,vi,&p);
  int nrot=0; for(int r=0;r<e->nrot;r++) if(e->rot[r]>>vi&1) nrot++; int inmux=0; for(int m=0;m<e->nmux;m++) if(e->muxv[m]>>vi&1) inmux=1;
  int adda=((e->addany>>vi)&1) && e->coef[vi];
  if(!inmux && nrot==0 && adda){ uint32_t K=evpre7(&p,0), c=evpre7(&p,1)-K; if(c&1){ uint32_t inv=c; for(int k=0;k<5;k++) inv*=2u-c*inv; uint32_t v=(0u-K)*inv; if(evpre7(&p,v)==0){ out[0]=v; return 1; } } }
  if(!inmux && nrot==1 && !adda && e->kind!=2){ for(int k=0;k<p.nw;k++){ int ie=p.isv[k][4], ix=p.isv[k][3]; if(ie==ix) continue; int t=p.t[k]; uint32_t sg=(k==0)?1u:0xFFFFFFFFu;
      uint32_t e0=ie?0:p.c[k][4], x0=ix?0:p.c[k][3]; uint32_t K=evpre7(&p,0)-sg*rr6(e0-x0,SH6[t]); uint32_t u=rl7(0u-sg*K,SH6[t]); uint32_t v= ie? x0+u : e0-u;
      if(evpre7(&p,v)==0){ out[0]=v; return 1; } } }
  uint64_t key=prekey7(&p); uint32_t cs[MAXC7+1]; int cn=c7get(key,cs); if(cn>=0){ CACHEHIT7++; int n=cn>maxout?maxout+1:cn; for(int k=0;k<n && k<maxout;k++) out[k]=cs[k]; return n; }
  if(*scans>=maxscan) return -1; (*scans)++; SCANS7++;
  uint32_t found[64]; int nf=0;
  #pragma omp parallel for schedule(dynamic) num_threads(SOLVTH6)
  for(long long blk=0; blk<256; blk++){ int stop; 
    #pragma omp atomic read
    stop=nf;
    if(stop>MAXC7) continue;
    uint32_t loc[MAXC7+2]; int ln=0; uint64_t lo=(uint64_t)blk<<24, hi=lo+(1ull<<24);
    for(uint64_t vv=lo; vv<hi; vv++){ if(evpre7(&p,(uint32_t)vv)==0){ if(ln<MAXC7+2) loc[ln++]=(uint32_t)vv; if(ln>MAXC7+1) break; } }
    if(ln){
      #pragma omp critical
      { for(int j=0;j<ln && nf<64;j++) found[nf++]=loc[j]; } } }
  int n = nf>MAXC7? MAXC7+1 : nf;   /* MAXC7+1 = "many" */
  uint32_t srt[64]; for(int j=0;j<nf;j++) srt[j]=found[j];
  for(int a=0;a<nf;a++) for(int b=a+1;b<nf;b++) if(srt[b]<srt[a]){ uint32_t t=srt[a]; srt[a]=srt[b]; srt[b]=t; }
  c7put(key,n,srt,1);
  int m=n>maxout?maxout+1:n; for(int k=0;k<m && k<maxout;k++) out[k]=srt[k]; return m; }
static int prop7(int report,int maxscan){
  for(int v=0;v<64;v++){ kn7[v]=0; curset7[v]=0; } for(int i=0;i<NE;i++) solved7[i]=0; int scans=0; k6();
  for(int iter=0; iter<12; iter++){ int changed=0;
    for(int i=0;i<NE;i++){ if(solved7[i]) continue; eq_t*e=&E[i];
      M64 sv=e->vars, unk=0, kno=0; for(int v=0;v<64;v++) if(sv>>v&1){ if(kn7[v]) kno|=1ull<<v; else unk|=1ull<<v; }
      int nu=__builtin_popcountll(unk); if(nu>1) continue;
      int kl[8], nk=0; long ncomb=1; int big=0; for(int v=0;v<64;v++) if(kno>>v&1){ if(nk<8){ kl[nk++]=v; ncomb*=kn7[v]; } else big=1; }
      if(big || ncomb>64) continue;
      if(nu==0){ int okany=0;
        for(long cb=0; cb<ncomb && !okany; cb++){ long r=cb; for(int j=0;j<nk;j++){ int v=kl[j]; cur7[v]=kv7[v][r%kn7[v]]; r/=kn7[v]; curset7[v]=1; }
          pre7_t p; mkpre7(i,-99,&p); if(evpre7(&p,0)==0) okany=1; }
        for(int j=0;j<nk;j++) curset7[kl[j]]=0;
        if(!okany){ snprintf(g_invalid,63,"%s-const",e->name); if(report) printf("  invalid: %s is fully determined by constants and fails for all %ld combinations\n",e->name,ncomb); return 0; }
        solved7[i]=1; continue; }
      int vi=__builtin_ctzll(unk); uint32_t sols[MAXC7+1]; int ns=0, many=0, undec=0;
      for(long cb=0; cb<ncomb; cb++){ long r=cb; for(int j=0;j<nk;j++){ int v=kl[j]; cur7[v]=kv7[v][r%kn7[v]]; r/=kn7[v]; curset7[v]=1; }
        uint32_t tmp[MAXC7+2]; int nt=solve1_7(i,vi,tmp,MAXC7,&scans,maxscan);
        if(nt<0){ undec=1; break; } if(nt>MAXC7){ many=1; break; }
        for(int k=0;k<nt;k++){ int dup=0; for(int j=0;j<ns;j++) if(sols[j]==tmp[k]) dup=1; if(!dup){ if(ns<MAXC7) sols[ns++]=tmp[k]; else many=1; } } }
      for(int j=0;j<nk;j++) curset7[kl[j]]=0;
      if(undec || many) continue;
      if(ns==0){ snprintf(g_invalid,63,"%s-unsolvable",e->name); if(report) printf("  invalid: %s has single unknown Q%d and no solution for all %ld combinations (exact)\n",e->name,vi-4,ncomb); return 0; }
      kn7[vi]=ns; for(int k=0;k<ns;k++) kv7[vi][k]=sols[k]; solved7[i]=1; changed=1;
      if(report) { printf("  const: Q%d from %s:",vi-4,e->name); for(int k=0;k<ns;k++) printf(" %08x",sols[k]); printf("\n"); } }
    if(!changed) break; }
  return 1; }
/* M13 = 0x80xxxxxx via window 13 or window 28: returns -1 invalid, 0 constant ok, 1 not constant (8-bit condition) */
static int m13_7(int report){ if(!PAD) return 0; int anyconst=0;
  int ws[2]={13,28};
  for(int k=0;k<2;k++){ int w=ws[k]; if(w>=NS) continue;
    int kl[5], nk=0; long ncomb=1; int unkn=0;
    for(int r=w-4;r<=w;r++){ sym_t q=sym(r); if(q.isv){ if(kn7[q.v]){ int dup=0; for(int j=0;j<nk;j++) if(kl[j]==q.v) dup=1; if(!dup){ kl[nk++]=q.v; ncomb*=kn7[q.v]; } } else unkn=1; } }
    if(ncomb>64) continue;
    /* independence of genuinely unknown registers (they may be eliminated by the mux) */
    int indep=1; if(unkn){ uint32_t w0=0; for(int f=0;f<4 && indep;f++){ fill7=0x9E3779B9u*(uint32_t)(f+1); for(int j=0;j<nk;j++){ cur7[kl[j]]=kv7[kl[j]][0]; curset7[kl[j]]=1; }
        uint32_t wv=0; { uint32_t a=val7(w-4,-99,0), z=val7(w-3,-99,0), y=val7(w-2,-99,0), x=val7(w-1,-99,0), e=val7(w,-99,0); uint32_t ff= w<16? ((x&y)|(~x&z)) : (w<32? ((x&z)|(y&~z)) : (x^y^z)); wv=rr6(e-x,SH6[w])-a-ff-K6[w]; }
        if(f==0) w0=wv; else if(wv!=w0) indep=0; }
      for(int j=0;j<nk;j++) curset7[kl[j]]=0; fill7=0; }
    if(!indep) continue;
    anyconst=1; int okany=0;
    for(long cb=0; cb<ncomb && !okany; cb++){ long r=cb; for(int j=0;j<nk;j++){ int v=kl[j]; cur7[v]=kv7[v][r%kn7[v]]; r/=kn7[v]; curset7[v]=1; }
      uint32_t a=val7(w-4,-99,0), z=val7(w-3,-99,0), y=val7(w-2,-99,0), x=val7(w-1,-99,0), e=val7(w,-99,0); uint32_t ff= w<16? ((x&y)|(~x&z)) : (w<32? ((x&z)|(y&~z)) : (x^y^z));
      uint32_t wv=rr6(e-x,SH6[w])-a-ff-K6[w]; if((wv>>24)==0x80u) okany=1; }
    for(int j=0;j<nk;j++) curset7[kl[j]]=0;
    if(!okany){ snprintf(g_invalid,63,"M13-w%d",w); if(report) printf("  invalid: M13 = w%d is constant (for all %ld combinations) with top byte != 0x80\n",w,ncomb); return -1; } }
  return anyconst?0:1; }
/* exact ABS cost of mux m in equation e when exactly one of its inputs is the unknown u and the others are design-time constants */
static double muxcost7(eq_t*e,int m,M64 U,int*exact){ *exact=0; int w=e->mxwin[m]; if(w<4 || w>=48) return 0;
  int rr[3]={w-1,w-2,w-3}; int u=-1; uint32_t cst[3]; int isu[3];
  for(int j=0;j<3;j++){ sym_t q=sym(rr[j]); isu[j]=0; if(!q.isv){ cst[j]=q.c; continue; } if(kn7[q.v]){ cst[j]=kv7[q.v][0]; continue; }
    if(U>>q.v&1){ if(u<0 || u==q.v){ u=q.v; isu[j]=1; cst[j]=0; continue; } return 0; } return 0; }   /* other-block variable: random per instance */
  if(u<0) return 0;
  uint32_t in0[3], in1[3]; for(int j=0;j<3;j++){ in0[j]=isu[j]?0u:cst[j]; in1[j]=isu[j]?0xFFFFFFFFu:cst[j]; }
  uint32_t g0,g1; if(w<16){ g0=(in0[0]&in0[1])|(~in0[0]&in0[2]); g1=(in1[0]&in1[1])|(~in1[0]&in1[2]); }
  else if(w<32){ g0=(in0[0]&in0[2])|(in0[1]&~in0[2]); g1=(in1[0]&in1[2])|(in1[1]&~in1[2]); } else { g0=in0[0]^in0[1]^in0[2]; g1=in1[0]^in1[1]^in1[2]; }
  uint32_t M=g0^g1, D=g0; *exact=1; int wm=__builtin_popcount(M);
  if(M==0xFFFFFFFFu){ int wd=__builtin_popcount(D); return wd<32-wd?wd:32-wd; }
  int a=__builtin_popcount(D&M), b=__builtin_popcount(M&~D); int c2=32-wm+(a<b?a:b); return wm<c2?wm:c2; }
static void add_window7(eq_t*e,int w){ int n0=e->nmux; add_window(e,w); for(int k=n0;k<e->nmux;k++) e->mxwin[k]=w; }
static void build(void){
  memset(E,0,sizeof E); NE=0; CUTBITS=0;
  for(int t=16;t<NS;t++){
    int g=gfun(t);
    int padw = getenv("PADWORDS")?atoi(getenv("PADWORDS")):3;   /* local 2026-09-24: bit0 = M14 fixed, bit1 = M15 fixed (M14 high bits free via long message) */
    if(PAD && ((g==14 && (padw&1)) || (g==15 && (padw&2)))){ // split: round-2 window alone and round-1 window alone (both equal a fixed word)
      uint32_t prhs = (g==14) ? (uint32_t)(8u*(unsigned)(getenv("PADLEN")?atoi(getenv("PADLEN")):119)) : 0u;
      eq_t*a=&E[NE++]; SIDE=1; add_window7(a,t); finish(a); sprintf(a->name,"R%d",t); a->kind=1; a->wt=t; a->wp=-1; a->rhs=prhs;
      eq_t*b=&E[NE++]; SIDE=1; add_window7(b,g); finish(b); sprintf(b->name,"M%d",g); b->kind=1; b->wt=g; b->wp=-1; b->rhs=prhs;
    } else { int partner=g;
      if(getenv("HUB3MASK")){ int hm=atoi(getenv("HUB3MASK"));
        if(t<32){ for(int t3=32;t3<NS;t3++) if(((hm>>(t3-32))&1) && gfun(t3)==g){ partner=t3; break; } }   // round-2 eq -> hub t3
        else if((hm>>(t-32))&1){ partner=g; eq_t*e=&E[NE++]; SIDE=1; add_window7(e,t); SIDE=-1; add_window7(e,partner); finish(e); sprintf(e->name,"C%d",t); e->kind=0; e->wt=t; e->wp=partner; continue; } }
      int p2 = (t>=32 && t<48 && getenv("PAIR3") && atoi(getenv("PAIR3"))==2);
      if(t>=32 && getenv("PAIR3MASK")) p2 = (atoi(getenv("PAIR3MASK"))>>(t-32))&1;   // per-equation choice: bit (t-32) set -> round-2 partner
      if(p2){ for(int u=16;u<32 && u<NS;u++) if((5*u+1)%16==g){ partner=u; break; } } // pair with the round-2 window of the same word
      if(t>=48 && getenv("PAIR4")){ int pm=atoi(getenv("PAIR4")); partner=g;
        if(pm==2){ for(int u=16;u<32;u++) if((5*u+1)%16==g){ partner=u; break; } }
        if(pm==3){ for(int u=32;u<48;u++) if((3*u+5)%16==g){ partner=u; break; } } }
      eq_t*e=&E[NE++]; SIDE=1; add_window7(e,t); SIDE=-1; add_window7(e,partner); finish(e); sprintf(e->name,"C%d",t); e->kind=0; e->wt=t; e->wp=partner; } }
  if(FREEIV){ // link equations: Q_{NS-4..NS-1} + IV = H (additive)
    int tr[4]={NS-4,NS-1,NS-2,NS-3}; int ir[4]={-4,-1,-2,-3}; // A: Q_{NS-4}+Q-4 ; B: Q_{NS-1}+Q-1 ; C: Q_{NS-2}+Q-2 ; D: Q_{NS-3}+Q-3
    for(int k=0;k<4;k++){ sym_t s1=sym(tr[k]), s2=sym(ir[k]); if(typ[IDX(tr[k])]==CO && typ[IDX(ir[k])]==CO) continue; /* local fix: FIXIVMASK pair (generic CV word + its target word) is consistent by construction -> no equation; pattern pairs stay (0-var eq = invalid) */ eq_t*e=&E[NE++]; if(s1.isv){ e->vars|=1ull<<s1.v; e->addany|=1ull<<s1.v; e->coef[s1.v]=1; } if(s2.isv){ e->vars|=1ull<<s2.v; e->addany|=1ull<<s2.v; e->coef[s2.v]=1; } sprintf(e->name,"L%d",k); e->kind=2; e->wt=tr[k]; e->wp=ir[k]; { int ti[4]={0,3,2,1}; e->rhs=TGT[ti[k]]+IVW[ti[k]]; } } } }
static M64 VARS; static int NVv, VLv[64];
static int matchv[64], matche[NEQ];
static int try_eq(int i,M64 allowed,M64*seen){ M64 cand=E[i].vars&allowed&~*seen;
  while(cand){ int v=__builtin_ctzll(cand); cand&=cand-1; *seen|=1ull<<v; if(matchv[v]<0 || try_eq(matchv[v],allowed,seen)){ matchv[v]=i; matche[i]=v; return 1; } } return 0; }
static int idx_[NEQ],low_[NEQ],onst[NEQ],stk[NEQ],sp,cnt,compid[NEQ],ncomp; static M64 adjm[NEQ];
static void tarjan(int u){ idx_[u]=low_[u]=cnt++; stk[sp++]=u; onst[u]=1; M64 a=adjm[u];
  while(a){ int w=__builtin_ctzll(a); a&=a-1; if(idx_[w]<0){ tarjan(w); if(low_[w]<low_[u]) low_[u]=low_[w]; } else if(onst[w] && idx_[w]<low_[u]) low_[u]=idx_[w]; }
  if(low_[u]==idx_[u]){ int w; do { w=stk[--sp]; onst[w]=0; compid[w]=ncomp; } while(w!=u); ncomp++; } }
static int g_m13=0; static int g_lin8=0; static int g_viol; static char gdesc[2048]; static int CONDW=1; static int g_inner=-1; static int ABSMODE=0;
static double eval_design(M64 freem,int c,char*desc){
  M64 allowed=VARS&~freem; for(int v=0;v<64;v++) matchv[v]=-1;
  for(int i=0;i<NE;i++){ matche[i]=-1; if(i==c) continue; M64 seen=0; if(!try_eq(i,allowed,&seen)) return -1; }
  for(int v=0;v<64;v++) if((allowed>>v&1) && matchv[v]<0) return -1;
  for(int i=0;i<NE;i++){ adjm[i]=0; if(i==c) continue; M64 vs=E[i].vars&allowed; while(vs){ int v=__builtin_ctzll(vs); vs&=vs-1; int j=matchv[v]; if(j>=0 && j!=i) adjm[i]|=1ull<<j; } }
  for(int i=0;i<NE;i++){ idx_[i]=-1; onst[i]=0; } sp=0; cnt=0; ncomp=0; for(int i=0;i<NE;i++) if(i!=c && idx_[i]<0) tarjan(i);
  double cost=0; int dl=0; if(desc) desc[0]=0; g_viol=0;
  static int c_exp[NEQ], c_nf[NEQ], c_nc[NEQ];
  if(ABSMODE){ double absb=0, wsum=0; static double bbk[NEQ], wkk[NEQ]; static int expk[NEQ];
    for(int k=ncomp-1;k>=0;k--){ M64 U=0; int sz=0; int eqs[NEQ]; for(int i=0;i<NE;i++) if(i!=c && compid[i]==k){ U|=1ull<<matche[i]; eqs[sz++]=i; }
      if(sz>BMAX) return -1; double bb=0; int nm=0;
      int sepk=0;   /* padm5: size-1 block whose pivot occurs only in terms without other unknowns -> f(v) = g(rest), precomputed table (J's W13 join) */
      if(sz==1 && getenv("TABLEJOIN")){ eq_t*e=&E[eqs[0]]; int v=matche[eqs[0]]; M64 vb=1ull<<v; sepk=1;
        for(int r=0;r<e->nrot;r++) if((e->rot[r]&vb) && (e->rot[r]&~vb)) sepk=0;
        for(int m=0;m<e->nmux;m++) if((e->muxv[m]&vb) && (e->muxv[m]&~vb)) sepk=0; }
      for(int q=0;q<sz;q++){ eq_t*e=&E[eqs[q]]; int v=matche[eqs[q]];
        int elsew=0; if(sz==1){ for(int r=0;r<e->nrot;r++) if(e->rot[r]>>v&1) elsew=1; if((e->addany>>v&1) && e->coef[v]) elsew=1; }
        for(int m=0;m<e->nmux;m++) if(e->muxv[m]&U){ int nd=__builtin_popcountll(e->muxv[m]&U); double cst;
          char tag=0;
          if(sz==1 && (!elsew || sepk)) cst=0; else { int ex=0; double c7=getenv("SOLVCHECK")? muxcost7(e,m,U,&ex) : 0; if(ex) cst=c7; else if(e->muxkind[m]==2) cst= GUESSMODE? gcost9(e,m,U,&tag) : ((e->muxx[m]&&nd>=3)?26.6:13.3); else cst=e->muxw[m]; }
          bb+=cst; nm++; if(desc && cst>0){ if(tag) dl+=sprintf(desc+dl," {%c%.0f %s}",tag,cst,e->name); else dl+=sprintf(desc+dl," {%s%.0f %s}",nd>=2?"F":"c",cst,e->name); } } }
      double wk;
      if(sz>=2) wk=pow(2,1.5*sz); else { int i=eqs[0]; int v=matche[i]; int nrot=0; for(int r=0;r<E[i].nrot;r++) if(E[i].rot[r]>>v&1) nrot++;
        int adda=(E[i].addany>>v)&1; int co=E[i].coef[v]; int addo=adda && (co&1);
        if((nrot==1&&!adda)||(nrot==0&&addo)||(nrot==0&&!adda&&nm>0)||sepk) wk=1; else wk=16; }
      if(desc && sepk && sz==1) dl+=sprintf(desc+dl," T");
      bbk[k]=bb; wkk[k]=wk; expk[k]=(bb>0); wsum+=wk; absb+=bb;
      if(desc){ if(sz==1) dl+=sprintf(desc+dl," %s->Q%d",E[eqs[0]].name,matche[eqs[0]]-4); else { dl+=sprintf(desc+dl," [%d:",sz); for(int q=0;q<sz;q++) dl+=sprintf(desc+dl," %s->Q%d",E[eqs[q]].name,matche[eqs[q]]-4); dl+=sprintf(desc+dl,"]"); } } }
    g_lin8=0; int nfw=__builtin_popcountll(freem); double m13b=(PAD && getenv("SOLVCHECK") && g_m13)?8.0:0.0; double sc=32+log2(wsum>1?wsum:1)+absb+m13b; g_inner=-1;
    if(getenv("INNERABS")){ /* inner word: free v the check depends on, no expensive block (absorbed mux, mask, size>=3) depends on v */
      static M64 depf[NEQ]; for(int k=0;k<ncomp;k++) depf[k]=0;
      for(int k=0;k<ncomp;k++) for(int i=0;i<NE;i++) if(i!=c && compid[i]==k){ depf[k]|=E[i].vars&freem;
          M64 vs=E[i].vars&allowed; while(vs){ int w=__builtin_ctzll(vs); vs&=vs-1; int j=matchv[w]; if(j>=0 && compid[j]!=k) depf[k]|=depf[compid[j]]; } }
      M64 depc=0; if(c>=0){ depc=E[c].vars&freem; M64 vs=E[c].vars&allowed; while(vs){ int w=__builtin_ctzll(vs); vs&=vs-1; int j=matchv[w]; if(j>=0) depc|=depf[compid[j]]; } }
      double bestsc=1e9; M64 cand=depc;
      int im2 = atoi(getenv("INNERABS"))==2;
      int lin_best=0;
      while(cand){ int v=__builtin_ctzll(cand); cand&=cand-1; int ok=1; double win=1, wout=0;
        for(int k=0;k<ncomp;k++){ if(depf[k]>>v&1){ if(expk[k]){ ok=0; break; } win+=wkk[k]; } else wout+=wkk[k]; }
        if(!ok) continue;
        int lin=0; double linbits=0;
        if(getenv("LINCONE")){ /* cone of v: v and the pivots of all blocks that depend on v */
          M64 C=1ull<<v; for(int i=0;i<NE;i++) if(i!=c && matche[i]>=0 && (depf[compid[i]]>>v&1)) C|=1ull<<matche[i];
          lin=1; linbits=0; for(int i=0;i<NE && lin;i++){ int inc = (i==c) || (i!=c && matche[i]>=0 && (depf[compid[i]]>>v&1)); if(!inc) continue;
            for(int m=0;m<E[i].nmux;m++) if(E[i].muxv[m]&C){
              if(getenv("LIN2")){ int ex=0; double cst=muxcost7(&E[i],m,C,&ex); if(ex){ linbits+=cst; continue; } }   /* LIN2: constant-mask mux in the cone: guess its mask bits */
              lin=0; break; } } }
        double o=absb+log2(wout>1?wout:1);
        if(im2){ /* padm5 INNERABS=2: each outer mux block is either absorbed (2^bb instances) or solved exactly by
                    enumerating all but one of its words (2^(32*(size-1)) work per instance, size 1: 2^32); best choice */
          int kb[NEQ], nb=0; for(int k=0;k<ncomp;k++) if(expk[k]) kb[nb++]=k;
          double best=1e9; if(nb>12) nb=12;
          for(int msk=0;msk<(1<<nb);msk++){ double ab=0, en=wout>1?wout:1;
            for(int q=0;q<nb;q++){ int k=kb[q]; if(msk>>q&1){ int sz=0; for(int i=0;i<NE;i++) if(i!=c && compid[i]==k) sz++; en+=pow(2,32.0*(sz>1?sz-1:1)); } else ab+=bbk[k]; }
            double tt=ab+log2(en); if(tt<best) best=tt; }
          o=best; }
        double nb8=getenv("NOISEBITS")?atof(getenv("NOISEBITS")):6.0;
        double in= lin? log2(win)+nb8+linbits : 32+log2(win); if(lin && linbits>=26) lin=0, in=32+log2(win); double t=(o>in? o+log2(1+pow(2,in-o)) : in+log2(1+pow(2,o-in))); t+=m13b;
        if(32.0*(nfw-1)<absb && !im2) t+=absb-32.0*(nfw-1);
        if(t<bestsc){ bestsc=t; g_inner=v; lin_best=lin; } }
      if(g_inner>=0 && bestsc<sc){ sc=bestsc; g_lin8=lin_best; } else if(32.0*nfw<sc) sc+=sc-32.0*nfw; }
    else if(32.0*nfw<sc) sc+=sc-32.0*nfw;
    g_viol=0; if(desc){ dl+=sprintf(desc+dl," ABS=%.1f",absb); if(g_inner>=0) dl+=sprintf(desc+dl," INNER=Q%d%s",g_inner-4,g_lin8?"(LIN)":""); } return sc; }
  for(int k=ncomp-1;k>=0;k--){ M64 U=0; int sz=0; int eqs[NEQ]; for(int i=0;i<NE;i++) if(i!=c && compid[i]==k){ U|=1ull<<matche[i]; eqs[sz++]=i; }
    if(sz>BMAX) return -1; int bits=0; c_nf[k]=0; c_nc[k]=0; c_exp[k]=0;
    for(int q=0;q<sz;q++){ eq_t*e=&E[eqs[q]]; for(int m=0;m<e->nmux;m++) if(e->muxv[m]&U){
        if(e->muxkind[m]==2){ int nd=__builtin_popcountll(e->muxv[m]&U); if(nd>=2) c_nf[k]++; else c_nc[k]++; g_viol+= nd>=2?100:CONDW; if(desc) dl+=sprintf(desc+dl," {%s %s}",nd>=2?"FATAL":"cond",e->name); continue; }
        bits+=e->muxw[m]; } }
    if(bits>20) return -1;
    if(sz==1 && bits==0){ int i=eqs[0]; int v=matche[i]; int nrot=0; for(int r=0;r<E[i].nrot;r++) if(E[i].rot[r]>>v&1) nrot++;
      int adda=(E[i].addany>>v)&1; int co=E[i].coef[v]; int addo=adda && (co&1);
      if((nrot==1&&!adda)||(nrot==0&&addo)) cost+=1; else { cost+=512; c_exp[k]=1; }
      if(c_nf[k] || (getenv("INNERSTRICT") && c_nc[k])) c_exp[k]=1;
      if(desc) dl+=sprintf(desc+dl," %s->Q%d",E[i].name,v-4); }
    else { c_exp[k]=(c_nf[k]>0 || bits>0 || (getenv("INNERSTRICT") && c_nc[k]>0)); cost+=pow(2,9+bits); if(desc){ dl+=sprintf(desc+dl," [%d:%db",sz,bits); for(int q=0;q<sz;q++) dl+=sprintf(desc+dl," %s->Q%d",E[eqs[q]].name,matche[eqs[q]]-4); dl+=sprintf(desc+dl,"]"); } } }
  // inner-word analysis: a free word v that the check depends on while no expensive component depends on v
  { static M64 depf[NEQ]; for(int k=0;k<ncomp;k++) depf[k]=0;
    for(int k=0;k<ncomp;k++) for(int i=0;i<NE;i++) if(i!=c && compid[i]==k){ depf[k]|=E[i].vars&freem;
        M64 vs=E[i].vars&allowed; while(vs){ int w=__builtin_ctzll(vs); vs&=vs-1; int j=matchv[w]; if(j>=0 && compid[j]!=k) depf[k]|=depf[compid[j]]; } }
    M64 depc=0; if(c>=0){ depc=E[c].vars&freem; M64 vs=E[c].vars&allowed; while(vs){ int w=__builtin_ctzll(vs); vs&=vs-1; int j=matchv[w]; if(j>=0) depc|=depf[compid[j]]; } }
    g_inner=-1; int bestn=999;
    M64 cand=depc; while(cand){ int v=__builtin_ctzll(cand); cand&=cand-1; int ok=1, n=0;
      for(int k=0;k<ncomp;k++) if(depf[k]>>v&1){ n++; if(c_exp[k]){ ok=0; break; } }
      if(ok && n<bestn){ bestn=n; g_inner=v; } }
    if(getenv("INNERMODE")){ int nfb=0, extra=0, nc=0; for(int k=0;k<ncomp;k++){ if(c_nf[k]>0) nfb++; if(c_nf[k]>1) extra+=c_nf[k]-1; nc+=c_nc[k]; }
      g_viol = (g_inner<0?1000:0) + 20*nfb + 100*extra + nc; }
    if(desc && g_inner>=0){ dl+=sprintf(desc+dl," INNER=Q%d(%d):",g_inner-4,bestn); for(int k=0;k<ncomp;k++) if(depf[k]>>g_inner&1) for(int i=0;i<NE;i++) if(i!=c && compid[i]==k) dl+=sprintf(desc+dl," %s",E[i].name); } }
  return 32+log2(cost>0?cost:1); }
static double best_for_cfg(int report){
  build(); VARS=0; for(int i=0;i<NE;i++) VARS|=E[i].vars; NVv=0; for(int v=0;v<64;v++) if(VARS>>v&1) VLv[NVv++]=v;
  g_invalid[0]=0; g_m13=0;
  if(getenv("SOLVCHECK")){ int maxscan=getenv("MAXSCAN")?atoi(getenv("MAXSCAN")):6;
    if(!prop7(report,maxscan)) return -1;
    int ms=m13_7(report); if(ms<0) return -1; g_m13=ms; }
  int zc=getenv("ZEROCHK")?1:0; int nfree=NVv-(NE-1)-zc; if(nfree<0) return -1;
  double best=1e9; char bd[2048]="", d[2048]; M64 bf=0; int bc=-1; long nd=0; int ix[64]; for(int i=0;i<nfree;i++) ix[i]=i;
  long maxcomb=getenv("MAXCOMB")?atol(getenv("MAXCOMB")):2000000; long comb=0;
  M64 forced=0; if(getenv("FREESET")){ char b[256]; strncpy(b,getenv("FREESET"),255); b[255]=0; for(char*t=strtok(b,",");t;t=strtok(NULL,",")){ int q; if(sscanf(t,"Q%d",&q)==1) forced|=1ull<<IDX(q); } }
  for(;;){ M64 fm=0; for(int i=0;i<nfree;i++) fm|=1ull<<VLv[ix[i]];
    if(forced && fm!=forced){ if(nfree==0 || ++comb>maxcomb) break; int i=nfree-1; while(i>=0 && ix[i]==NVv-nfree+i) i--; if(i<0) break; ix[i]++; for(int j=i+1;j<nfree;j++) ix[j]=ix[j-1]+1; continue; }
    for(int c=(zc?-1:0);c<(zc?0:NE);c++){ double s=eval_design(fm,c,d); if(s>0){ s+=g_viol; if(zc) s-=32; nd++; if(s<best){ best=s; strcpy(bd,d); bf=fm; bc=c; } } }
    if(nfree==0 || ++comb>maxcomb) break; int i=nfree-1; while(i>=0 && ix[i]==NVv-nfree+i) i--; if(i<0) break; ix[i]++; for(int j=i+1;j<nfree;j++) ix[j]=ix[j-1]+1; }
  if(report){ if(nd){ printf("  designs=%ld best=%.1f cut=%d free=",nd,best,CUTBITS); for(int v=0;v<64;v++) if(bf>>v&1) printf("Q%d,",v-4); printf(" check=%s blocks:%s\n",bc>=0?E[bc].name:"none",bd); } else printf("  no design (vars=%d eqs=%d nfree=%d)\n",NVv,NE,nfree); }
  return nd?best:-1; }
static const char*TN[]={"V","Z","O","TB","TF","XE","CO"};
static void init_types(void){
  for(int i=0;i<72;i++){ typ[i]=V; cval[i]=0; }
  for(int k=0;k<4;k++){ int i=IDX(-4+k); if(!FREEIV){ typ[i]=CO; cval[i]=IVW[k]; } }
  for(int k=0;k<4;k++){ int i=IDX(NS-4+k); if(!FREEIV){ typ[i]=CO; cval[i]=TGT[k]; } }
  for(int r=NS;r<68;r++) typ[IDX(r)]=CO;
  /* local addition 2026-09-24: FIXIVMASK (FREEIV mode) keeps chaining-value word k (bit k: 0=A,1=D,2=C,3=B) and its linked
     target word as generic constants (block 1 then need not hit that word) */
  /* padm5: TGTFREE (fixed-IV mode): target word k (bit k: 0=A=Q_{N-4}, 1=D, 2=C, 3=B) is a free output (split-CV idea: block 1 leaves
     these chaining-value words to the last block as generic inputs, and only has to hit the others) */
  if(!FREEIV && getenv("TGTFREE")){ int tf=atoi(getenv("TGTFREE")); for(int k=0;k<4;k++) if(tf>>k&1){ typ[IDX(NS-4+k)]=V; cval[IDX(NS-4+k)]=0; } }
  if(FREEIV && getenv("FIXIVMASK")){ int fm=atoi(getenv("FIXIVMASK")); for(int k=0;k<4;k++) if(fm>>k&1){ typ[IDX(-4+k)]=CO; cval[IDX(-4+k)]=IVW[k]; typ[IDX(NS-4+k)]=CO; cval[IDX(NS-4+k)]=TGT[k]; } } }
static void parse(const char*s){ char buf[2048]; strncpy(buf,s,2047); buf[2047]=0;
  for(char*t=strtok(buf," ");t;t=strtok(NULL," ")){ int q; char ty[8]; if(sscanf(t,"Q%d=%7s",&q,ty)==2) for(int k=1;k<6;k++) if(!strcmp(ty,TN[k])){ if(q==-4 && k==TB){ printf("  invalid binding Q-4=TB (no Q-5)\n"); exit(0); } typ[IDX(q)]=k; } } }
int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: padm N pad freeiv BMAX cfg \"...\" | scan n seed maxbind\n"); return 2; }
  NS=atoi(argv[1]); PAD=atoi(argv[2]); FREEIV=atoi(argv[3]); BMAX=atoi(argv[4]); if(getenv("CONDW")) CONDW=atoi(getenv("CONDW")); if(getenv("ABSMODE")) ABSMODE=1; if(getenv("GUESSMODE")) GUESSMODE=1; if(getenv("GUESS1")) GUESS1=atof(getenv("GUESS1")); if(getenv("GUESS2")) GUESS2=atof(getenv("GUESS2")); if(getenv("SOLVTH")) SOLVTH6=atoi(getenv("SOLVTH"));
  // target state for H=0c8337a7... (single block, standard IV): A,B,C,D = 3ff2600b 6f6c890e 1ab499a6 716a73d7
  uint32_t A=0x3ff2600b,B=0x6f6c890e,C=0x1ab499a6,D=0x716a73d7; if(getenv("TGT32")){ A=0x40ae9f56;B=0x7e4464d7;C=0x21a7ad70;D=0x701aafc2; }
  if(getenv("TGTS")){ unsigned a,b,c,d; if(sscanf(getenv("TGTS"),"%x %x %x %x",&a,&b,&c,&d)==4){ A=a;B=b;C=c;D=d; } }   /* local addition 2026-09-24: target state (A B C D) */
  TGT[0]=A; TGT[1]=D; TGT[2]=C; TGT[3]=B;   // Q_{N-4}=A, Q_{N-3}=D, Q_{N-2}=C, Q_{N-1}=B
  if(!strcmp(argv[5],"show")){ init_types(); parse(argv[6]); build();   // per-equation structure after bindings
    for(int i=0;i<NE;i++){ eq_t*e=&E[i]; printf("%-4s vars:",e->name); for(int v=0;v<64;v++) if(e->vars>>v&1) printf(" Q%d",v-4);
      printf(" | rot:"); for(int r=0;r<e->nrot;r++){ printf(" ("); for(int v=0;v<64;v++) if(e->rot[r]>>v&1) printf("Q%d ",v-4); printf(")"); }
      printf(" | add:"); for(int v=0;v<64;v++) if((e->addany>>v&1) && e->coef[v]) printf(" %+dQ%d",e->coef[v],v-4);
      printf(" | mux:"); for(int m=0;m<e->nmux;m++){ printf(" [%s",e->muxkind[m]==2?"full":"mask"); for(int v=0;v<64;v++) if(e->muxv[m]>>v&1) printf(" Q%d",v-4); if(e->muxkind[m]==1) printf(" w=%d",e->muxw[m]); printf("]"); }
      printf("\n"); } return 0; }
  if(!strcmp(argv[5],"cfg")){ init_types(); parse(argv[6]); best_for_cfg(1); return 0; }
  if(!strcmp(argv[5],"anneal")){ // simulated annealing over binding configurations (Discovery 2026-09-24)
    long iters=atol(argv[6]); srand(atoi(argv[7])); double T=argc>8?atof(argv[8]):40.0; int mindof=argc>9?atoi(argv[9]):1;
    int lo=FREEIV?-4:0, hi=FREEIV?NS:NS-4; int cur[72], best_t[72]; double cs=1e9, bs=1e9;
    int anntgt = getenv("ANNEAL_TGT")?1:0; if(anntgt && !FREEIV) hi=NS;   /* local: target registers may get patterns (block-1 targets) */
    init_types(); if(getenv("BASE")) parse(getenv("BASE"));
    static int held[72]; memset(held,0,sizeof held);   /* padm5: HOLD="Q-1=Z Q0=O" keeps these bindings fixed during annealing */
    if(getenv("HOLD")){ parse(getenv("HOLD")); char hb[512]; strncpy(hb,getenv("HOLD"),511); hb[511]=0; for(char*t=strtok(hb," ");t;t=strtok(NULL," ")){ int q; if(sscanf(t,"Q%d=",&q)==1) held[IDX(q)]=1; } }
    for(int i=0;i<72;i++) cur[i]=typ[i];
    #define EVAL(sc) { build(); VARS=0; for(int i_=0;i_<NE;i_++) VARS|=E[i_].vars; int nv_=0; for(int v_=0;v_<64;v_++) if(VARS>>v_&1) nv_++; \
      int dof_=nv_-NE; double b_=(dof_<mindof)?-1:best_for_cfg(0); sc=(b_>0)?b_:5000.0+100.0*(dof_<mindof?mindof-dof_:0); }
    EVAL(cs); bs=cs; for(int i=0;i<72;i++) best_t[i]=cur[i];
    if(cs<5000){ printf("anneal it=-1 score %.1f cfg:",cs); for(int q=lo;q<hi;q++) if(typ[IDX(q)]&&typ[IDX(q)]!=CO) printf(" Q%d=%s",q,TN[typ[IDX(q)]]); printf("\n"); best_for_cfg(1); fflush(stdout); }   // start design (BASE) is reported too
    for(long it=0;it<iters;it++){ double temp=T*(1.0-(double)it/iters)+0.5;
      int r=lo+rand()%(hi-lo); int t=rand()%(getenv("NOTF")?4:5); if(t==3 && r==-4) continue; if(held[IDX(r)]) continue; int old=typ[IDX(r)]; if(old==t) continue;
      if(t==TF && (r+1>=(FREEIV?NS:NS-3) || typ[IDX(r+1)]==TB)) continue; if(t==TB && r-1>=-4 && typ[IDX(r-1)]==TF) continue;   /* padm5: TF moves, no 2-cycles, never onto Q_NS */ if(old==CO && !(anntgt && r>=NS-4 && r<NS)) continue;   /* local: never rebind fixed words (except target patterns) */
      if(anntgt && r>=NS-4 && r<NS && t==V){ t=CO; }   /* local fix: target words are patterns (Z/O/TB) or stay generic constants, never free */
      if(old==t) continue;
      typ[IDX(r)]=t; double ns; EVAL(ns);
      if(ns<=cs || exp((cs-ns)/temp) > (double)rand()/RAND_MAX){ cs=ns; if(ns<bs){ bs=ns; for(int i=0;i<72;i++) best_t[i]=typ[i];
            printf("anneal it=%ld score %.1f cfg:",it,bs); for(int q=lo;q<hi;q++) if(typ[IDX(q)]&&typ[IDX(q)]!=CO) printf(" Q%d=%s",q,TN[typ[IDX(q)]]); printf("\n"); best_for_cfg(1); fflush(stdout); } }
      else typ[IDX(r)]=old; }
    printf("# anneal done best=%.1f\n",bs); return 0; }
  long n=atol(argv[6]); srand(atoi(argv[7])); int maxb=atoi(argv[8]); double gb=1e9;
  for(long it=0;it<n;it++){ init_types(); int nb=1+rand()%maxb; for(int k=0;k<nb;k++){ int lo=FREEIV?-4:0; int hi=FREEIV?NS:NS-4; int r=lo+rand()%(hi-lo); int t=1+rand()%3; if(r==-4 && t==TB) t=Z; typ[IDX(r)]=t; }
    if(getenv("BASE")) parse(getenv("BASE"));
    double b=best_for_cfg(0); if(b>0 && b<=gb){ gb=b; printf("score %.1f cfg:",b); for(int r=(FREEIV?-4:0);r<(FREEIV?NS:NS-4);r++) if(typ[IDX(r)]&&typ[IDX(r)]!=CO) printf(" Q%d=%s",r,TN[typ[IDX(r)]]); printf("\n"); best_for_cfg(1); fflush(stdout); } }
  printf("# done best=%.1f\n",gb); return 0; }
