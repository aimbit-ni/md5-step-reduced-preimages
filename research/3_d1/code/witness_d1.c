// witness_d1.c — rebuilds an N32 preimage from its 6-word witness (Q15, Q18, Q17b, Q6, u=Q27, Q10) with the
// D1 construction (gpu/d1gpu4.cu model code), checks all 16 equations and prints the block (2026-09-24).
// Usage: witness_d1 Q15 Q18 Q17b Q6 u Q10   (hex)
#define EMU
#define NO_MAIN
#include "../gpu/d1gpu4.cu"
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: witness_d1 Q15 Q18 Q17b Q6 u Q10\n"); return 2; }
  setup(5,5,48);
  Hit h; h.Q15=strtoul(argv[1],0,16); h.Q18=strtoul(argv[2],0,16); h.Q17b=strtoul(argv[3],0,16);
  h.Q6=strtoul(argv[4],0,16); h.u=strtoul(argv[5],0,16); h.Q10=strtoul(argv[6],0,16);
  emit_hit(h); return 0; }
