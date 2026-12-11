/*
 * concat_family_search.c
 * Theoretical DFR search: binary Goppa inner code + one-point AG outer code.
 * C99, no codeword/generator construction.
 *
 * Goppa assumptions: binary square-free Goppa code, [n_i, >= n_i-m_i*t, >=2t+1].
 * AG assumptions: one-point evaluation code C_L(D,M P), k >= M+1-g,
 *                 d >= n_o-M. These are designed lower bounds.
 * Hermite profile: y^q+y=x^(q+1) over GF(q^2), n=q^3, g=q(q-1)/2.
 * Miura C_ab profile: gcd(a,b)=1, g=(a-1)(b-1)/2; n and field degree supplied.
 * BBGS profile: q, field degree, n and genus supplied by the caller.
 * Miura/BBGS n,g are inputs, not independently certified by this program.
 */
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#define LN2 0.69314718055994530942
#define MAX_OUTER 65535U
#define MAX_TESTS 100000UL
#define MAX_CELLS 100000000UL
#define MAX_RESULTS 2048U

typedef struct {
    unsigned mi, ni, t, ki, mo, no, M, ko, d;
    double logdfr;
} Result;

static Result results[MAX_RESULTS];
static unsigned nresults;
static unsigned long tests, cells;

static int pu(const char *s, unsigned *v) {
    char *e; unsigned long x;
    errno=0; x=strtoul(s,&e,10);
    if(errno || e==s || *e || x>0xffffffffUL) return 0;
    *v=(unsigned)x; return 1;
}
static int pd(const char *s, double *v) {
    char *e; double x;
    errno=0; x=strtod(s,&e);
    if(errno || e==s || *e || !isfinite(x)) return 0;
    *v=x; return 1;
}
static double ladd(double a,double b) {
    double h,l;
    if(a==-HUGE_VAL) return b;
    if(b==-HUGE_VAL) return a;
    h=a>b?a:b; l=a>b?b:a;
    if(l-h < -60.0) return h;
    return h+log1p(exp((l-h)*LN2))/LN2;
}
static double binom_tail(unsigned n,unsigned t,double p) {
    unsigned j; double lp,lq,x,sum;
    if(t>=n || p<=0.0) return -HUGE_VAL;
    if(p>=1.0) return 0.0;
    lp=log(p)/LN2; lq=log1p(-p)/LN2;
    x=(double)n*lq;
    for(j=0;j<=t;++j)
        x+=log((double)(n-j)/(double)(j+1U))/LN2+lp-lq;
    sum=x;
    for(j=t+1U;j<n;++j) {
        x+=log((double)(n-j)/(double)(j+1U))/LN2+lp-lq;
        sum=ladd(sum,x);
    }
    return sum>0.0?0.0:sum;
}
/* Outer strict BDD: iid symbol errors, no erasures. */
static double outer_tail(unsigned n,unsigned d,double logp) {
    unsigned t=(d-1U)/2U,j;
    double lp=logp,lq,x,sum;
    if(logp==-HUGE_VAL) return -HUGE_VAL;
    if(logp>=0.0) return 0.0;
    lq=(logp < -1070.0)?0.0:log1p(-exp(logp*LN2))/LN2;
    x=(double)n*lq;
    for(j=0;j<=t;++j)
        x+=log((double)(n-j)/(double)(j+1U))/LN2+lp-lq;
    sum=x;
    for(j=t+1U;j<n;++j) {
        x+=log((double)(n-j)/(double)(j+1U))/LN2+lp-lq;
        sum=ladd(sum,x);
    }
    return sum>0.0?0.0:sum;
}
static int cmp_result(const void *aa,const void *bb) {
    const Result *a=(const Result *)aa,*b=(const Result *)bb;
    if(a->logdfr<b->logdfr) return -1;
    if(a->logdfr>b->logdfr) return 1;
    if(a->mi!=b->mi) return a->mi<b->mi?-1:1;
    if(a->ni!=b->ni) return a->ni<b->ni?-1:1;
    if(a->t!=b->t) return a->t<b->t?-1:1;
    return a->M<b->M?-1:(a->M>b->M?1:0);
}
static int add_result(Result r,double target) {
    if(r.logdfr>target) return 1;
    if(nresults>=MAX_RESULTS) return 0;
    results[nresults++]=r; return 1;
}
static int is_pow2(unsigned x) { return x && !(x&(x-1U)); }
static unsigned log2u(unsigned x) { unsigned r=0; while(x>1U){x>>=1;++r;} return r; }
static unsigned gcd_u(unsigned a,unsigned b) { while(b){unsigned t=a%b;a=b;b=t;}return a; }

static void usage(const char *p) {
    printf("Usage: %s --curve hermite|miura|bbgs --channel-p P --target-log2 X [options]\n",p);
    puts("Binary Goppa inner options:");
    puts("  --goppa-m-min M --goppa-m-max M --goppa-n-min N --goppa-n-max N");
    puts("  --goppa-t-min T --goppa-t-max T");
    puts("AG curve options:");
    puts("  Hermite: --q Q (q must be a power of two; n=q^3, g=q(q-1)/2 over GF(q^2))");
    puts("  Miura C_ab: --a A --b B --outer-m M --outer-n N (g=(a-1)(b-1)/2, gcd(a,b)=1)");
    puts("  BBGS: --q Q --outer-m M --outer-n N --outer-g G (n,g supplied from curve data)");
    puts("  All: --outer-M-min M --outer-M-max M [--top N]");
    puts("Target may be a negative log2 value, e.g. -128, or 2^-128.");
    puts("Output is CSV. No finite-field curve or code is constructed.");
}
int main(int argc,char **argv) {
    const char *curve=NULL;
    unsigned q=0,a=0,b=0,mo=0,no=0,g=0;
    unsigned mmin=8,mmax=8,nmin=64,nmax=255,tmin=1,tmax=8;
    unsigned Mmin=0,Mmax=0,top=100;
    double pc=-1.0,target=0.0;
    int hpc=0,htarget=0,hm=0,hn=0,hg=0,ha=0,hb=0;
    int i,stopped=0;
    for(i=1;i<argc;++i) {
#define UOPT(S,V,F) if(!strcmp(argv[i],S)&&i+1<argc){F=pu(argv[++i],&V);if(!F)return 2;}
        if(!strcmp(argv[i],"--help")||!strcmp(argv[i],"-h")){usage(argv[0]);return 0;}
        else if(!strcmp(argv[i],"--curve")&&i+1<argc) curve=argv[++i];
        else if(!strcmp(argv[i],"--channel-p")&&i+1<argc){if(!pd(argv[++i],&pc))return 2;hpc=1;}
        else if(!strcmp(argv[i],"--target-log2")&&i+1<argc) { const char *s=argv[++i]; if(!strncmp(s,"2^-",3)){double z;if(!pd(s+3,&z)||z<0)return 2;target=-z;}else if(!pd(s,&target)||target>0)return 2;htarget=1; }
        else UOPT("--q",q,hm)
        else UOPT("--a",a,ha)
        else UOPT("--b",b,hb)
        else UOPT("--outer-m",mo,hm)
        else UOPT("--outer-n",no,hn)
        else UOPT("--outer-g",g,hg)
        else UOPT("--goppa-m-min",mmin,hm)
        else UOPT("--goppa-m-max",mmax,hm)
        else UOPT("--goppa-n-min",nmin,hn)
        else UOPT("--goppa-n-max",nmax,hn)
        else UOPT("--goppa-t-min",tmin,hm)
        else UOPT("--goppa-t-max",tmax,hm)
        else UOPT("--outer-M-min",Mmin,hm)
        else UOPT("--outer-M-max",Mmax,hm)
        else UOPT("--top",top,hm)
        else {fprintf(stderr,"Unknown option: %s\n",argv[i]);usage(argv[0]);return 2;}
#undef UOPT
    }
    if(!curve||!hpc||!htarget||pc<0.0||pc>0.5||mmin<2||mmin>mmax||mmax>16||
       nmin<2||nmin>nmax||tmin<1||tmin>tmax||top==0) {
        fputs("Invalid or missing required parameters.\n",stderr);usage(argv[0]);return 2;
    }
    if(!strcmp(curve,"hermite")) {
        if(!hm || !is_pow2(q) || q<2 || q>32) {fputs("Hermite requires power-of-two --q (2..32).\n",stderr);return 2;}
        mo=2U*log2u(q); no=q*q*q; g=q*(q-1U)/2U;
    } else if(!strcmp(curve,"miura")) {
        if(!ha||!hb||!hm||!hn||!mo||!no||gcd_u(a,b)!=1U||a<2||b<2) {
            fputs("Miura C_ab requires coprime a,b and explicit outer-m,n.\n",stderr);return 2;
        }
        {
            unsigned long long gg=((unsigned long long)(a-1U)*(unsigned long long)(b-1U))/2ULL;
            if(gg>65534ULL) {
                fputs("Miura genus is outside supported range.\n",stderr);return 2;
            }
            g=(unsigned)gg;
        }
    } else if(!strcmp(curve,"bbgs")) {
        if(!hm||!hn||!hg||!q||!mo||!no||!g) {
            fputs("BBGS requires q, outer-m, outer-n and outer-g.\n",stderr);return 2;
        }
    } else { fputs("Unknown curve family.\n",stderr);return 2; }
    if(mo==0||mo>16||no==0||no>MAX_OUTER||g>=no||nmax>65536U||
       (Mmax&&Mmin>Mmax)) {fputs("Curve or parameter range invalid.\n",stderr);return 2;}
    if(Mmin==0) Mmin=2U*g;
    if(Mmax==0||Mmax>=no) Mmax=no-1U;
    if(Mmin<=g) Mmin=g+1U;
    if(Mmin>Mmax) {fputs("No valid AG divisor degree range.\n",stderr);return 2;}

    printf("# model=Goppa-inner+AG-outer, curve=%s, field=GF(2^%u), n_outer=%u, genus=%u\n",curve,mo,no,g);
    if(!strcmp(curve,"hermite")) printf("# Hermite: y^%u+y=x^%u, q=%u, n=q^3, g=q(q-1)/2\n",q,q+1U,q);
    if(!strcmp(curve,"miura")) printf("# Miura C_ab: a=%u,b=%u; g=(a-1)(b-1)/2; n and field degree supplied\n",a,b);
    if(!strcmp(curve,"bbgs")) printf("# BBGS: q=%u; n,g,field degree supplied; curve existence/point count not certified\n",q);
    puts("rank,inner_family,m,n,t,k_lower,d_lower,outer_curve,outer_m,n_outer,g,M,k_lower,d_lower,concat_n_bits,concat_k_selected,concat_d_lower,log2_DFR_upper,rate");
    for(unsigned mi=mmin;mi<=mmax&&!stopped;++mi) {
        unsigned maxfield=(1U<<mi);
        unsigned ni_last=nmax<maxfield?nmax:maxfield;
        for(unsigned ni=nmin;ni<=ni_last&&!stopped;++ni) {
            for(unsigned ti=tmin;ti<=tmax&&ti<=(ni-1U)/2U&&!stopped;++ti) {
                unsigned long long mt=(unsigned long long)mi*ti;
                unsigned long long ki;
                double lp;
                if(mt>=ni || ni>(1U<<mi)-(unsigned)ti) continue;
                ki=(unsigned long long)ni-mt;
                if(ki<mo) continue;
                lp=binom_tail(ni,ti,pc);
                for(unsigned M=Mmin;M<=Mmax;++M) {
                    unsigned ko=M+1U-g, d=no-M;
                    Result r;
                    if(ko==0||ko>no||d<1||d>no-ko+1U) continue;
                    if(tests>=MAX_TESTS||(unsigned long)no*d>MAX_CELLS-cells){stopped=1;break;}
                    ++tests; cells+=(unsigned long)no*d;
                    r.mi=mi;r.ni=ni;r.t=ti;r.ki=(unsigned)ki;r.mo=mo;r.no=no;
                    r.M=M;r.ko=ko;r.d=d;r.logdfr=outer_tail(no,d,lp);
                    if(!add_result(r,target)){stopped=1;break;}
                }
            }
        }
    }
    if(nresults>1U) qsort(results,nresults,sizeof(results[0]),cmp_result);
    for(i=0;i<(int)nresults&&i<(int)top;++i) {
        Result *r=&results[i];
        printf("%d,binary-goppa,%u,%u,%u,%u,>=%u,%s,%u,%u,%u,%u,%u,>=%u,%u,%u,%.12g,%.12g\n",
          i+1,r->mi,r->ni,r->t,r->ki,2U*r->t+1U,curve,r->mo,r->no,g,r->M,r->ko,r->d,
          r->ni*r->no,r->mo*r->ko,(2U*r->t+1U)*r->d,r->logdfr,
          (double)(r->mo*r->ko)/(double)(r->ni*r->no));
    }
    fprintf(stderr,"tested=%lu candidates_meeting_target=%u displayed=%u\n",tests,nresults,nresults<top?nresults:top);
    if(stopped) fputs("Search stopped at safety/result limit; narrow the parameter ranges.\n",stderr);
    if(!nresults) puts("# no candidates met the target");
    if(!strcmp(curve,"miura")||!strcmp(curve,"bbgs"))
        puts("# NOTE: caller-supplied curve n,g/field parameters are not independently certified.");
    puts("# DFR is a conservative BDD upper bound; code construction and decoder behavior are not simulated.");
    return stopped?1:0;
}
