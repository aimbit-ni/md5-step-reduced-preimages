// Structural elimination search for MD5-N preimage with constants and adjacent ties.
// Types per Q_k (k=0..NV-1): V (var), Z (0), O (-1), TB (Q_k = Q_{k-1}), TF (Q_k=Q_{k+1}, only k=NV-1 -> target)
// Generalized pivots: a constraint with exactly one unknown var symbol can be solved.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int N, NV, NC;
enum {V=0,Z=1,O=2,TB=3,TF=4};
static const char* TN[]={"V","Z","O","TB","TF"};
// symbol ids: vars 0..NV-1 ; ZERO=100, ONE=101, fixed generic = 200+pos
#define SZERO 100
#define SONE 101
static int typ[64];
static int sym_of(int p){ // p in -4..N-1
    if(p<0 || p>NV-1) return 200+p+4;
    int t=typ[p];
    if(t==V) return p;
    if(t==Z) return SZERO;
    if(t==O) return SONE;
    if(t==TB) return sym_of(p-1);
    if(t==TF) return sym_of(p+1);
    return -1;
}
static int g(int i){ return (5*i+1)%16; }
static inline int isvar(int s){ return s>=0 && s<NV; }
static uint32_t window_mask(int t){
    int a=sym_of(t-4), z=sym_of(t-3), y=sym_of(t-2), x=sym_of(t-1), e=sym_of(t);
    uint32_t m=0;
    #define ADD(s) do{ if(isvar(s)) m|=1u<<(s);}while(0)
    ADD(a); ADD(e); ADD(x);
    if(t<16){ // F = x?y:z
        if(x==SZERO) ADD(z);
        else if(x==SONE) ADD(y);
        else if(y==z) ADD(y);
        else { ADD(y); ADD(z); }
    } else { // G = z?x:y
        if(z==SZERO) ADD(y);
        else if(z==SONE) ; // G = x (already added)
        else if(x==y) ; // G = x
        else { ADD(y); ADD(z); }
    }
    return m;
}
static uint32_t cm[32]; static int cid[32];
static int peel(int check, int *ord){
    int rem[32], nr=0; for(int c=0;c<NC;c++) if(c!=check) rem[nr++]=c;
    int no=0;
    while(nr){
        uint32_t once=0,twice=0;
        for(int k=0;k<nr;k++){ twice|=once&cm[rem[k]]; once|=cm[rem[k]]; }
        uint32_t single=once&~twice; int hit=-1;
        for(int k=0;k<nr;k++){ if(cm[rem[k]]&single){hit=k;break;} }
        if(hit<0) return 0;
        uint32_t mm=cm[rem[hit]]&single; int v=__builtin_ctz(mm);
        ord[2*no]=rem[hit]; ord[2*no+1]=v; no++;
        rem[hit]=rem[--nr];
    }
    return no;
}
static int pos[32], K;
static long found=0, tested=0;
static int maxprint=50;
static void evaluate(void){
    tested++;
    // constraint masks
    for(int c=0;c<NC;c++){ int i=16+c; cm[c]=window_mask(i)|window_mask(g(i)); cid[c]=i; }
    // count var symbols
    int nvar=0; for(int k=0;k<NV;k++) if(typ[k]==V) nvar++;
    for(int ch=0; ch<NC; ch++){
        int ord[64];
        int no=peel(ch, ord);
        if(no){
            found++;
            if(found<=maxprint){
                printf("r=1 nvar=%d free=%d types:",nvar,nvar-(NC-1));
                for(int k=0;k<NV;k++) if(typ[k]!=V) printf(" Q%d=%s",k,TN[typ[k]]);
                printf(" | check=C%d | solve order:",16+ch);
                for(int j=no-1;j>=0;j--) printf(" C%d->Q%d",cid[ord[2*j]],ord[2*j+1]);
                printf("\n");
            }
        }
    }
}
static void rec_types(int idx){
    if(idx==K){ evaluate(); return; }
    int p=pos[idx]; int nopt = (p==NV-1)?5:4;
    for(int t=1;t<nopt;t++){ typ[p]=t; rec_types(idx+1); }
    typ[p]=V;
}
static void rec_pos(int idx, int start){
    if(idx==K){ rec_types(0); return; }
    for(int p=start;p<NV;p++){ pos[idx]=p; rec_pos(idx+1,p+1); }
}
int main(int argc, char**argv){
    N=atoi(argv[1]); int kmin=atoi(argv[2]), kmax=atoi(argv[3]);
    if(argc>4) maxprint=atoi(argv[4]);
    NV=N-4; NC=N-16;
    for(int k=0;k<NV;k++) typ[k]=V;
    for(K=kmin;K<=kmax;K++){
        found=0; tested=0;
        rec_pos(0,0);
        printf("# N=%d k=%d tested=%ld r1_found=%ld\n",N,K,tested,found); fflush(stdout);
    }
    return 0;
}
