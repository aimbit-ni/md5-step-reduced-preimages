// d1finish.c — for a D1-consistent instance (Q15,Q17,Q18,u), solve the triple {Q10,Q14,Q21} by brute force
// over Q10 and print the full register vector Q0..Q27 plus the C18 residual (Discovery 2026-09-23).
// Usage: d1finish Q15 Q17 Q18 u   (hex)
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
int main(int argc,char**argv){
  uint32_t Q[32]={0}; uint32_t Q15=strtoul(argv[1],0,16),Q17=strtoul(argv[2],0,16),Q18=strtoul(argv[3],0,16),u=strtoul(argv[4],0,16);
  // sequential part (same as d1proto)
  uint32_t L19=rotr(ONES-Q18,20)-Q15-((Q18&Q15)|(Q17&~Q15))-K[19]; Q[0]=B0+rotl(L19+A0+F(B0,C0,D0)+K[0],7);
  Q[1]=Q[0]+rotl(1u-Q15-K[16]+D0+F(Q[0],B0,C0)+K[1],12);
  Q[2]=Q[1]+rotl(rotr(T29-T28,9)+1u-T28-K[29]+C0+F(Q[1],Q[0],B0)+K[2],17);
  Q[3]=Q[2]+rotl(2u-K[26]+B0+F(Q[2],Q[1],Q[0])+K[3],22);
  Q[4]=Q[3]+rotl(2u-K[23]+Q[0]+F(Q[3],Q[2],Q[1])+K[4],7);
  Q[5]=Q[4]+rotl(0u-Q15-(Q17|Q18)-K[20]+Q[1]+F(Q[4],Q[3],Q[2])+K[5],12);
  Q[6]=Q[5]+rotl(rotr(Q17-Q15,9)+1u-Q15-K[17]+Q[2]+F(Q[5],Q[4],Q[3])+K[6],17);
  Q[7]=Q[6];
  uint32_t c31p=rotr(T31-T30,20)-G(T30,T29,T28)-K[31];
  Q[8]=Q[6]+rotl(rotr(u+1u,20)+2u-K[27]+Q[4]+(Q[6]|Q[5])+K[8],7);
  Q[9]=u-c31p-1u-Q[8]-K[12];
  Q[24]=rotr(T28-u,5)-u-K[28]+Q[9]+K[13];
  Q[27]=u; Q[11]=0; Q[12]=ONES; Q[13]=ONES; Q[15]=Q15; Q[16]=Q15; Q[17]=Q17; Q[18]=Q18;
  Q[19]=ONES; Q[20]=ONES; Q[22]=ONES; Q[23]=ONES; Q[25]=ONES; Q[26]=ONES;
  // triple: brute force Q10
  int nr=0; uint32_t sol10[64];
  #pragma omp parallel for schedule(static)
  for(int64_t x=0;x<(1ll<<32);x++){ uint32_t Q10=(uint32_t)x;
    uint32_t R21=rotr(Q10-Q[9],17)-Q[6]-F(Q[9],Q[8],Q[7])-K[10]+Q17-1u+K[21];
    uint32_t Q21=rotl(R21,9)-1u;
    uint32_t L25=rotr(~Q[24],9)-Q21-Q[24]-K[25];
    uint32_t Q14=rotl(L25+Q10-1u+K[14],17)-1u;
    uint32_t L22=rotr(~Q21,14)-Q18-Q21-K[22];
    uint32_t R22=rotr(Q15-Q14,22)+1u-K[15];
    if(L22==R22){
      #pragma omp critical
      { if(nr<64) sol10[nr]=Q10; nr++; } } }
  printf("triple roots=%d\n",nr);
  for(int i=0;i<nr && i<64;i++){ uint32_t Q10=sol10[i];
    uint32_t R21=rotr(Q10-Q[9],17)-Q[6]-F(Q[9],Q[8],Q[7])-K[10]+Q17-1u+K[21]; uint32_t Q21=rotl(R21,9)-1u;
    uint32_t L25=rotr(~Q[24],9)-Q21-Q[24]-K[25]; uint32_t Q14=rotl(L25+Q10-1u+K[14],17)-1u;
    Q[10]=Q10; Q[14]=Q14; Q[21]=Q21;
    uint32_t L18=rotr(Q18-Q17,14)-Q14-(Q17&Q15)-K[18]; uint32_t R18=rotr(Q[11]-Q10,22)-Q[7]-F(Q10,Q[9],Q[8])-K[11];
    printf("QVEC"); for(int j=0;j<28;j++) printf(" %08x",Q[j]); printf("  C18res=%08x\n",L18-R18); }
  return 0; }
