// dumpnoise.c — writes the noise tables of ../n34abs2.c (sorted by frequency) and the 3-block slope lam3 for gpu/n34abs.cu
#define main n34abs_main
#include "../n34abs2.c"
#undef main
int main(int argc,char**argv){ init(); int K1=atoi(argv[1]), K3=atoi(argv[2]); build_noise(atol(argv[3]),strtoull(argv[4],0,10),K1,K3,1);
  uint64_t s=99; early((u32)sm(&s),(u32)sm(&s)); bQ9=(u32)sm(&s); bQ11=(u32)sm(&s); bQ24=(u32)sm(&s); bF987=F(bQ9,q(8),q(7));
  u64 l3=subN(h21N(1),h21N(0)); u64 l31=subN(g31N(1),g31N(0));
  FILE*f=fopen(argv[5],"w"); fprintf(f,"%d %d\n",nnt31,nnt3); for(int k=0;k<nnt31;k++) fprintf(f,"%08llx\n",(unsigned long long)nt31[k]); for(int k=0;k<nnt3;k++) fprintf(f,"%08llx\n",(unsigned long long)nt3[k]); fclose(f);
  printf("lam31=%llx lam3=%llx gcd3=%llu\n",(unsigned long long)l31,(unsigned long long)l3,(unsigned long long)gcdu(l3,N)); return 0; }
