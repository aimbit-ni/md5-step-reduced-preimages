// d1n33cpu.c — N33 variant (includes gpu/d1n33.cu). Env DEBUG=1: every triple solution is checked against
// all equations of steps 16..32 (expect exactly C18 open). d1cpu.c — CPU (OpenMP) version of the optimized D1 pipeline from gpu/d1gpu4.cu (2026-09-23):
// stage 1 + a_reach, backward/forward reachability table, pruned steering DFS, linear-form 4-block check
// with 32-bit candidates, triple by linearization, check C18. Reuses the model code of gpu/d1gpu4.cu (EMU).
// Usage: d1cpu seed outcomes_per_thread threads [z15 z18 K]
#define EMU
#define NO_MAIN
#include "../gpu/d1n33.cu"
#include <omp.h>
int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10); long per=atol(argv[2]); int th=atoi(argv[3]);
  int z15=argc>4?atoi(argv[4]):5, z18=argc>5?atoi(argv[5]):5, Kc=argc>6?atoi(argv[6]):48;
  setup(z15,z18,Kc,getenv("MGMAX")?atoi(getenv("MGMAX")):32); omp_set_num_threads(th);
  unsigned long long T_out=0,T_live=0,T_q6=0,T_cons=0,T_tri=0,T_hit=0,T_dok=0,T_dbad=0,T_gen=0,T_near=0; int DBG=getenv("DEBUG")!=0; int MGMAX=getenv("MGMAX")?atoi(getenv("MGMAX")):32; double t0=omp_get_wtime();
  #pragma omp parallel reduction(+:T_out,T_live,T_q6,T_cons,T_tri,T_hit,T_dok,T_dbad,T_gen,T_near)
  { const Cst&c=hc; const uint32_t*K=c.K; uint64_t s=seed*0x100000001B3ull ^ (uint64_t)(omp_get_thread_num()+1)*0x9E3779B97F4A7C15ull;
    for(long it=0;it<per;it++){
      uint32_t Z15=0,Z18=0; while(__builtin_popcount(Z15)<c.z15) Z15|=1u<<(sm(&s)&31); while(__builtin_popcount(Z18)<c.z18) Z18|=1u<<(sm(&s)&31);
      uint32_t Q15=~Z15,Q18=~Z18,Zm=Z15|Z18; uint32_t Q17b=(uint32_t)sm(&s)&Zm; uint32_t Q[6]; TT tt=tconst(c,Q15,Q17b,Q18);
      T_gen++; if(__builtin_popcount(tt.Mg)>MGMAX){ it--; continue; }
      seq6(c,tt.L29c,Q15,Q17b,Q18,Q); T_out++;
      uint32_t a=c.c30+Q[3], D=Q[5]^Q[4]; if(!a_reach(tt.Mg,tt.T28,a,Q[4],D)) continue;
      OC o; o.Q15=Q15;o.Q18=Q18;o.Q17b=Q17b;o.Zm=Zm;o.Q2=Q[2];o.Q3=Q[3];o.Q4=Q[4];o.Q5=Q[5];o.a=a;o.D=D;
      o.kap=1u-Q15-K[17]+Q[2]+F(Q[5],Q[4],Q[3])+K[6]; o.T28=tt.T28; o.Mg=tt.Mg; o.c31p=tt.c31p; o.L29c=tt.L29c;
      o.uB0=(uint32_t)fold( mulN(md(-(int64_t)beta4(c,tt.T28,tt.c31p,Q[4],Q[5],0u)),c.lam4i) + N - mulN(c.B2,(uint64_t)Q[5]) );
      if(!build_can(c,o)) continue; T_live++;
      for(int g=0;g<4;g++){ int st0=((g&1)<<2)|(((g>>1)&1)<<3)|((g&1)<<4)|(((g>>1)&1)<<5); if(!((o.can[0]>>st0)&1)) continue;
        uint32_t pre[33]; uint8_t sts[33],vn[33]; int dep=0; pre[0]=0; sts[0]=(uint8_t)st0; vn[0]=0;
        while(dep>=0){
          if(dep==32){ dep--; uint32_t Q6=pre[32]; T_q6++;
            uint32_t k30=c.c30+o.Q3+F(Q6,o.Q5,o.Q4); uint32_t gs=(k30^o.T28)&o.Mg;
            uint32_t u0=(uint32_t)fold((uint64_t)o.uB0 + mulN(c.B1,Q6) + mulN(c.B2,(uint64_t)(Q6|o.Q5)));
            for(int w=0;w<c.NW;w++){ uint32_t ww=c.W32[w]; uint32_t uu=u0-ww; if(u0<ww) uu-=1u;
              if(((uu&o.Mg)!=gs) && !(uu==0 && ((ONES&o.Mg)==gs))) continue;
              for(int alt=0;alt<(uu==0?2:1);alt++){ uint32_t u=alt?ONES:uu; if((u&o.Mg)!=gs) continue;
                uint32_t q8,q9,q24; if(phi4(c,o.T28,o.c31p,o.Q4,o.Q5,Q6,u,&q8,&q9,&q24)!=0) continue;
                T_cons++; uint32_t Q17=o.Q15+rotl(rotr(Q6-o.Q5,17)-o.kap,9);
                Tri tr={Q6,q9,q8,o.Q15,Q17,o.Q18,q24}; uint32_t seen[48]; int ns=0;
                for(int smp=0;smp<96 && ns<48;smp++){ uint32_t x=(uint32_t)sm(&s),a1,b1; uint64_t v=md((int64_t)fold(phi3(c,tr,x,&a1,&b1))-(int64_t)mulN(c.lam3,x));
                  int dup=0; for(int k=0;k<ns;k++) if(seen[k]==(uint32_t)v){dup=1;break;} if(dup) continue; seen[ns++]=(uint32_t)v;
                  uint32_t xs[16]; int nxs=solve3(c,md(-(int64_t)v),xs);
                  for(int t=0;t<nxs;t++){ uint32_t Q10=xs[t],Q14,Q21; if(phi3(c,tr,Q10,&Q14,&Q21)!=0) continue; T_tri++;
                    if(DBG){ Hit hd={o.Q15,o.Q18,o.Q17b,Q6,u,Q10}; uint32_t Qx[37],blk[16]; uint32_t vm=build_qx(hd,Qx,blk);
                      if(getenv("DUMP") && T_dok==0){
                        #pragma omp critical
                        { printf("DUMP block="); for(int g=0;g<16;g++) for(int b=0;b<4;b++) printf("%02x",(blk[g]>>(8*b))&0xff); printf(" Q="); for(int i=0;i<37;i++) printf("%08x ",Qx[i]); printf("\n"); } } if(vm==(1u<<2)) T_dok++; else if(vm==0) T_dok++; else { T_dbad++; if(T_dbad<4) fprintf(stderr,"DEBUG viol=%05x\n",vm); } }
                    uint32_t L18=rotr(o.Q18-Q17,14)-Q14-(Q17&o.Q15)-K[18]; uint32_t R18=rotr(0u-Q10,22)-Q6-F(Q10,q9,q8)-K[11];
                    if(((L18^R18)&0xFFFu)==0) T_near++;
                    if(L18==R18){ T_hit++;
                      #pragma omp critical
                      { Hit h={o.Q15,o.Q18,o.Q17b,Q6,u,Q10}; emit_hit(h); } } } } } }
            continue; }
          if(vn[dep]>1){ dep--; continue; }
          int v=vn[dep]++; int ns2; if(!step6(c,o,dep,sts[dep],v,&ns2) || !((o.can[dep+1]>>ns2)&1)) continue;
          pre[dep+1]=pre[dep]|((uint32_t)v<<dep); sts[dep+1]=(uint8_t)ns2; vn[dep+1]=0; dep++; } } } }
  double dt=omp_get_wtime()-t0;
  printf("# gen=%llu outcomes=%llu live=%llu q6=%llu cons=%llu tri=%llu hits=%llu time=%.1fs  tri/s=%.0f  debug_ok=%llu debug_bad=%llu near12=%llu\n",T_gen,T_out,T_live,T_q6,T_cons,T_tri,T_hit,dt,T_tri/dt,T_dok,T_dbad,T_near);
  return 0; }
