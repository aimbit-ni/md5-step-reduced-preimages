// n34f1.c — N34 design F1 (Discovery 2026-09-24): D1 bindings without Q11=0, plus Q28 = Q29 = Q30 = T30 (TF).
// Bindings Q12=Q13=Q19=Q20=Q22=Q23=Q25=Q26=~0, Q16=Q15, Q28=Q29=T30. Outer free words Q17, Q18 give the early chain
// Q15, Q0..Q8 (Q27 constant from C33); inner free word Q9 gives Q24 (C24) and Q11 (C28); the 3-block {C21,C22,C25}
// gives Q21, Q14, Q10; residuals C31 (to be steered) and C18 (check).
// Mode "stat <outer pairs> <Q9 per pair> <seed>": P(condition (i)) = P((Q9 ^ R) & ~Q11 == 0) with R = RR(~Q11,7) - Q8 - K12 - w31,
// i.e. the part of C31 that depends only on Q9 and early values; compares with the independence estimate E[(3/4)^32].
// Mode "check <n> <seed>": early chain + Q24, Q11 against the generic window formulas (C16,C17,C19,C20,C23,C24,C26,C27,
// C28,C29,C30,C32,C33); the 3-block is closed with a planted Q21 (C22 -> Q14, C25 -> Q10) so that C21 becomes a check.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef uint32_t u32;
static u32 K[64]; static const int S[64]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22,5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20,
 4,11,16,23,4,11,16,23,4,11,16,23,4,11,16,23,6,10,15,21,6,10,15,21,6,10,15,21,6,10,15,21};
static inline u32 rl(u32 x,int c){ return (x<<c)|(x>>(32-c)); }
static inline u32 rr(u32 x,int c){ return (x>>c)|(x<<(32-c)); }
static inline u32 F(u32 x,u32 y,u32 z){ return (x&y)|(~x&z); }
static inline u32 G(u32 x,u32 y,u32 z){ return (x&z)|(y&~z); }
static inline u32 H(u32 x,u32 y,u32 z){ return x^y^z; }
#define O 0xFFFFFFFFu
static u32 Q[38];
#define q(i) Q[(i)+4]
static const u32 T30=0x40ae9f56u, T31=0x701aafc2u, T32=0x21a7ad70u, T33=0x7e4464d7u;
static int gfun(int t){ return t<16?t:(t<32?(5*t+1)%16:(3*t+5)%16); }
static int partner(int t){ int g=gfun(t); if(t>=32){ for(int u=16;u<32;u++) if((5*u+1)%16==g) return u; } return g; }
static u32 wgen(int t){ u32 f= t<16? F(q(t-1),q(t-2),q(t-3)) : t<32? G(q(t-1),q(t-2),q(t-3)) : H(q(t-1),q(t-2),q(t-3));
  return rr(q(t)-q(t-1),S[t]) - q(t-4) - f - K[t]; }
static u32 W31;
static void init(void){ for(int i=0;i<64;i++) K[i]=(u32)(fabs(sin(i+1.0))*4294967296.0);
  q(-4)=0x67452301u; q(-1)=0xEFCDAB89u; q(-2)=0x98BADCFEu; q(-3)=0x10325476u; q(30)=T30; q(31)=T31; q(32)=T32; q(33)=T33;
  for(int r=0;r<30;r++) q(r)=0; q(12)=q(13)=q(19)=q(20)=q(22)=q(23)=q(25)=q(26)=O; q(28)=q(29)=T30; }
// early chain from outer (Q17, Q18)
static void early(u32 f17,u32 f18){
  q(17)=f17; q(18)=f18;
  u32 w32=rr(T32-T31,4)-q(28)-H(T31,T30,q(29))-K[32];                       // constant
  q(15)=0u-(q(17)|q(18))-K[20]-w32; q(16)=q(15);                           // C32 (w20 = -Q15 - (Q17|Q18) - K20)
  u32 w19=rr(q(19)-q(18),20)-q(15)-G(q(18),q(17),q(16))-K[19];
  q(0)=q(-1)+rl(w19+q(-4)+F(q(-1),q(-2),q(-3))+K[0],7);                    // C19 -> Q0
  u32 w16=rr(q(16)-q(15),5)-q(12)-G(q(15),0,q(13))-K[16];                  // = 1 - Q15 - K16 (G(Q15,.,~0) = Q15)
  q(1)=q(0)+rl(w16+q(-3)+F(q(0),q(-1),q(-2))+K[1],12);                     // C16 -> Q1
  u32 w29=rr(q(29)-q(28),9)-q(25)-G(q(28),0,q(26))-K[29];                  // constant (G(.,.,~0) = x)
  q(2)=q(1)+rl(w29+q(-2)+F(q(1),q(0),q(-1))+K[2],17);                      // C29 -> Q2
  u32 w26=rr(q(26)-q(25),5)-q(22)-G(q(25),0,q(23))-K[26];
  q(3)=q(2)+rl(w26+q(-1)+F(q(2),q(1),q(0))+K[3],22);                       // C26 -> Q3
  u32 w23=rr(q(23)-q(22),20)-q(19)-G(q(22),0,q(20))-K[23];
  q(4)=q(3)+rl(w23+q(0)+F(q(3),q(2),q(1))+K[4],7);                         // C23 -> Q4
  u32 w20=rr(q(20)-q(19),5)-q(16)-G(q(19),q(18),q(17))-K[20];
  q(5)=q(4)+rl(w20+q(1)+F(q(4),q(3),q(2))+K[5],12);                        // C20 -> Q5
  u32 w17=rr(q(17)-q(16),9)-q(13)-G(q(16),q(15),0)-K[17];
  q(6)=q(5)+rl(w17+q(2)+F(q(5),q(4),q(3))+K[6],17);                        // C17 -> Q6
  u32 w30=rr(q(30)-q(29),14)-q(26)-G(q(29),q(28),0)-K[30];                 // constant (G(T30,T30,.) = T30)
  q(7)=q(6)+rl(w30+q(3)+F(q(6),q(5),q(4))+K[7],22);                        // C30 -> Q7
  u32 w33=rr(T33-T32,11)-q(29)-H(T32,T31,T30)-K[33];
  q(27)=rl(w33-2u+K[27],20)-1u;                                            // C33 (w27 = RR(Q27+1,20) + 2 - K27) -> Q27
  u32 w27=rr(q(27)-q(26),20)-q(23)-G(q(26),q(25),0)-K[27];
  q(8)=q(7)+rl(w27+q(4)+F(q(7),q(6),q(5))+K[8],7);                         // C27 -> Q8
  W31=rr(q(31)-q(30),20)-q(27)-G(q(30),q(29),q(28))-K[31]; }
// inner part for Q9: Q24 (C24) and Q11 (C28)
static inline void inner(u32 f9){ q(9)=f9;
  u32 w9=rr(q(9)-q(8),12)-q(5)-F(q(8),q(7),q(6))-K[9];
  q(24)=q(23)+rl(w9+q(20)+G(q(23),q(22),0)+K[24],5);                       // C24 (G(~0,~0,.) = ~0)
  u32 w28=rr(q(28)-q(27),5)-q(24)-G(q(27),q(26),q(25))-K[28];
  q(11)=0u-q(9)-K[13]-w28; }                                               // C28 (w13 = -Q9 - Q11 - K13)
static uint64_t sm(uint64_t*s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: n34f1 stat <pairs> <q9 per pair> <seed> | check <n> <seed>\n"); return 2; }
  init();
  if(!strcmp(argv[1],"check")){ long n=atol(argv[2]); uint64_t s=strtoull(argv[3],0,10); long bad=0, c21ok=0;
    for(long i=0;i<n;i++){ early((u32)sm(&s),(u32)sm(&s)); inner((u32)sm(&s)); q(21)=(u32)sm(&s);
      // C22 -> Q14 : RR(Q15 - Q14, 22) = w22 + Q11 - 1 + K15  (w15 = RR(Q15-Q14,22) - Q11 + 1 - K15)
      u32 w22=rr(q(22)-q(21),14)-q(18)-G(q(21),q(20),q(19))-K[22];
      q(14)=q(15)-rl(w22+q(11)-1u+K[15],22);
      // C25 -> Q10 : w14 = RR(Q14+1,17) - Q10 + 1 - K14 = w25
      u32 w25=rr(q(25)-q(24),9)-q(21)-G(q(24),q(23),q(22))-K[25];
      q(10)=rr(q(14)+1u,17)+1u-K[14]-w25;
      int eqs[]={16,17,19,20,22,23,24,25,26,27,28,29,30,32,33};
      for(unsigned k=0;k<sizeof eqs/sizeof eqs[0];k++){ int t=eqs[k]; if(wgen(t)!=wgen(partner(t))){ bad++; if(bad<6) fprintf(stderr,"C%d fails (i=%ld)\n",t,i); } }
      if(wgen(21)==wgen(partner(21))) c21ok++; }
    printf("check: %ld random (Q17,Q18,Q9,Q21): %ld equation failures among C16,C17,C19,C20,C22..C30,C32,C33; C21 held %ld times (expected ~0)\n",n,bad,c21ok);
    return bad?1:0; }
  if(!strcmp(argv[1],"stat")){ long np=atol(argv[2]), nq=atol(argv[3]); uint64_t s=strtoull(argv[4],0,10); long hit=0, tot=0; double ind=0;
    for(long p=0;p<np;p++){ early((u32)sm(&s),(u32)sm(&s));
      for(long j=0;j<nq;j++){ inner((u32)sm(&s)); u32 R=rr(~q(11),7)-q(8)-K[12]-W31;
        if(((q(9)^R)&~q(11))==0) hit++; tot++; ind+=pow(0.5,__builtin_popcount(~q(11))); } }
    printf("stat: %ld samples, condition (i) held %ld times = 2^%.2f; independence estimate E[2^-zeros(Q11)] = 2^%.2f\n",tot,hit,log2((double)hit/tot),log2(ind/tot));
    return 0; }
  return 2; }
