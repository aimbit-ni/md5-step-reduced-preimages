/* Second independent check: RFC 1321 style step macros, truncated after N steps,
   prints (A,B,C,D) little-endian hex before feed-forward. Written separately from the solver. */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#define ROL(x,c) (((x)<<(c))|((x)>>(32-(c))))
static const uint32_t T[64]={
0xd76aa478,0xe8c7b756,0x242070db,0xc1bdceee,0xf57c0faf,0x4787c62a,0xa8304613,0xfd469501,
0x698098d8,0x8b44f7af,0xffff5bb1,0x895cd7be,0x6b901122,0xfd987193,0xa679438e,0x49b40821,
0xf61e2562,0xc040b340,0x265e5a51,0xe9b6c7aa,0xd62f105d,0x02441453,0xd8a1e681,0xe7d3fbc8,
0x21e1cde6,0xc33707d6,0xf4d50d87,0x455a14ed,0xa9e3e905,0xfcefa3f8,0x676f02d9,0x8d2a4c8a,
0xfffa3942,0x8771f681,0x6d9d6122,0xfde5380c,0xa4beea44,0x4bdecfa9,0xf6bb4b60,0xbebfbc70,
0x289b7ec6,0xeaa127fa,0xd4ef3085,0x04881d05,0xd9d4d039,0xe6db99e5,0x1fa27cf8,0xc4ac5665,
0xf4292244,0x432aff97,0xab9423a7,0xfc93a039,0x655b59c3,0x8f0ccc92,0xffeff47d,0x85845dd1,
0x6fa87e4f,0xfe2ce6e0,0xa3014314,0x4e0811a1,0xf7537e82,0xbd3af235,0x2ad7d2bb,0xeb86d391};
/* RFC 1321 round tables: message index and shift for each of the 64 operations */
static const int X[64]={0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15, 1,6,11,0,5,10,15,4,9,14,3,8,13,2,7,12,
 5,8,11,14,1,4,7,10,13,0,3,6,9,12,15,2, 0,7,14,5,12,3,10,1,8,15,6,13,4,11,2,9};
static const int R[64]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22, 5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20,
 4,11,16,23,4,11,16,23,4,11,16,23,4,11,16,23, 6,10,15,21,6,10,15,21,6,10,15,21,6,10,15,21};
int main(int argc,char**argv){
  int n=atoi(argv[1]); const char*h=argv[2]; uint32_t w[16]; unsigned char b[64];
  for(int i=0;i<64;i++){ unsigned v; sscanf(h+2*i,"%2x",&v); b[i]=v; }
  for(int i=0;i<16;i++) w[i]=b[4*i]|b[4*i+1]<<8|b[4*i+2]<<16|(uint32_t)b[4*i+3]<<24;
  uint32_t r[4]={0x67452301,0xefcdab89,0x98badcfe,0x10325476}; /* a,b,c,d */
  /* RFC: a = b + ((a + fun(b,c,d) + X[k] + T[i]) <<< s), then roles rotate (a,b,c,d)->(d,a,b,c) */
  for(int i=0;i<n;i++){
    uint32_t a=r[0],bb=r[1],c=r[2],d=r[3],f;
    if(i<16) f=(bb&c)|(~bb&d); else if(i<32) f=(bb&d)|(c&~d); else if(i<48) f=bb^c^d; else f=c^(bb|~d);
    uint32_t na=bb+ROL(a+f+w[X[i]]+T[i],R[i]);
    r[0]=d; r[1]=na; r[2]=bb; r[3]=c;
  }
  for(int k=0;k<4;k++) printf("%02x%02x%02x%02x",r[k]&255,(r[k]>>8)&255,(r[k]>>16)&255,r[k]>>24);
  printf("\n"); return 0;
}
