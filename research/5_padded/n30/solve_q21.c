// all Q21 with ROTR(~Q21,14) - Q21 - K22 == 0 (padded N30 family, W22 = 0 with Q18 = 0, Q19 = Q22 = ~0)
#include <stdint.h>
#include <stdio.h>
static inline uint32_t rotr(uint32_t x,int s){return (x>>s)|(x<<(32-s));}
int main(void){ const uint32_t K22=0xD8A1E681u; unsigned long n=0;
  for(uint64_t q=0;q<(1ull<<32);q++){ uint32_t Q=(uint32_t)q; if((uint32_t)(rotr(~Q,14)-Q-K22)==0){ printf("Q21=%08x\n",Q); n++; } }
  printf("solutions=%lu\n",n); return 0; }
