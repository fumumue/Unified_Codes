/*
 * concat_family_search.c
 * Theoretical DFR search: Goppa/Alternant/RM inner code + RS/one-point AG outer code.
 * C99, no codeword/generator construction.
 *
 * Goppa assumptions: binary square-free Goppa code, [n_i, >= n_i-m_i*t, >=2t+1].
 * AG assumptions: one-point evaluation code C_L(D,M P), k >= M+1-g,
 *                 d >= n_o-M. These are designed lower bounds.
 * Hermite profile: y^q+y=x^(q+1) over GF(q^2), n=q^3, g=q(q-1)/2.
 * Miura C_ab profile: gcd(a,b)=1, g=(a-1)(b-1)/2; n and field degree supplied.
 * BBGS profile: q, field degree, n and genus supplied by the caller.
 * Suzuki uses its standard profile; Miura/BBGS n,g are inputs, not independently certified.
 * RM(r,m): [2^m, sum_{j=0}^r C(m,j), 2^(m-r)] exactly.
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
    unsigned mi, ni, t, ki, ksi, di, radius, mo, no, M, ko, d, repeat;
    double logdfr;
} Result;

static Result results[MAX_RESULTS];
static unsigned nresults;
static unsigned long tests, cells;
static double target_min=-HUGE_VAL, target_max=0.0;
static double rate_min=0.0, rate_max=1.0;
static int sort_by_rate=0;
static unsigned top_limit=10;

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
static double result_rate(const Result *r) {
    return (double)(r->mo*r->ko)/(double)(r->ni*r->no);
}
static int cmp_result(const void *aa,const void *bb) {
    const Result *a=(const Result *)aa,*b=(const Result *)bb;
    if(sort_by_rate) {
        double ra=result_rate(a);
        double rb=result_rate(b);
        if(ra>rb) return -1;
        if(ra<rb) return 1;
        /* For equal rates, prefer the smaller DFR (more negative log2). */
        if(a->logdfr<b->logdfr) return -1;
        if(a->logdfr>b->logdfr) return 1;
    } else {
        /* Closest to the upper edge of the accepted DFR interval first. */
        if(a->logdfr>b->logdfr) return -1;
        if(a->logdfr<b->logdfr) return 1;
    }
    if(a->mi!=b->mi) return a->mi<b->mi?-1:1;
    if(a->ni!=b->ni) return a->ni<b->ni?-1:1;
    if(a->t!=b->t) return a->t<b->t?-1:1;
    return a->M<b->M?-1:(a->M>b->M?1:0);
}
static int add_result(Result r) {
    double rate=result_rate(&r);
    if(rate<rate_min || rate>rate_max) return 1;
    if(r.logdfr<target_min || r.logdfr>target_max) return 1;
    if(nresults < top_limit) {
        if(nresults>=MAX_RESULTS) return 0;
        results[nresults++]=r;
        return 1;
    }
    /* Retain only the best requested top-N candidates. */
    {
        unsigned worst=0,j;
        for(j=1;j<nresults;++j)
            if(cmp_result(&results[worst],&results[j])<0) worst=j;
        if(cmp_result(&r,&results[worst])<0) results[worst]=r;
    }
    return 1;
}
static int is_pow2(unsigned x) { return x && !(x&(x-1U)); }
static unsigned log2u(unsigned x) { unsigned r=0; while(x>1U){x>>=1;++r;} return r; }
static unsigned gcd_u(unsigned a,unsigned b) { while(b){unsigned t=a%b;a=b;b=t;}return a; }
/* Serre's refinement of the Hasse-Weil upper bound for a smooth projective curve. */
static unsigned long long serre_point_upper(unsigned q,unsigned genus) {
    unsigned b=(unsigned)(2.0*sqrt((double)q));
    return (unsigned long long)q+1ULL+(unsigned long long)genus*b;
}

static void usage(const char *p) {
    printf("Usage: %s --curve hermite|miura|bbgs|suzuki|rs --channel-p P [--target-log2 X | --target-log2-min L --target-log2-max U] [options]\n",p);
    puts("Inner options: --inner-family goppa|alternant|rm (default goppa)");
    puts("  Goppa/Alternant: --goppa-m M or --goppa-m-min/max M; --goppa-n-min/max N; --goppa-t-min/max T");
    puts("  --inner-k K (selected inner dimension; default outer symbol width; --goppa-k is an alias)");
    puts("  RM: --rm-m M --rm-r R [--rm-repeat N] (repeated RM(R,M), exact length and distance)");
    puts("AG curve options:");
    puts("  Hermite: --q Q (GF(q^2), n=q^3, g=q(q-1)/2)");
    puts("  Suzuki: --q Q=2^(2s+1), s>=1 (GF(q), n=q^2, g=q0(q-1), q0=2^s)");
    puts("  Miura: --a A --b B --outer-m M --outer-n N; BBGS: --q Q --outer-m M --outer-n N --outer-g G");
    puts("  RS: --outer-m M --outer-n N (<=2^M-1); --outer-k-min/max K (or --outer-k K)");
    puts("  AG: --outer-M-min/max M; all modes accept --top N");
    puts("  --sort dfr|rate (rate: concatenated rate descending)");
    puts("  --rate-min R --rate-max R (inclusive concatenated-code rate interval, 0..1)");
    puts("Use --target-log2 X for an upper bound, or --target-log2-min L --target-log2-max U for an inclusive interval.");
    puts("Output is CSV. No finite-field curve or code is constructed.");
}
int main(int argc,char **argv) {
    const char *curve=NULL, *inner_family="goppa";
    unsigned q=0,a=0,b=0,mo=0,no=0,g=0,goppa_k=0,rm_m=0,rm_r=0,rm_repeat=1;
    unsigned mmin=8,mmax=8,nmin=64,nmax=255,tmin=1,tmax=8;
    unsigned Mmin=0,Mmax=0,top=100;
    double pc=-1.0,target=0.0;
    int hpc=0,htarget=0,hmin=0,hmax=0,hm=0,hn=0,hg=0,ha=0,hb=0,hrmm=0,hrmr=0,hrmrepeat=0;
    int i,stopped=0;
    for(i=1;i<argc;++i) {
#define UOPT(S,V,F) if(!strcmp(argv[i],S)&&i+1<argc){F=pu(argv[++i],&V);if(!F)return 2;}
        if(!strcmp(argv[i],"--help")||!strcmp(argv[i],"-h")){usage(argv[0]);return 0;}
        else if(!strcmp(argv[i],"--curve")&&i+1<argc) curve=argv[++i];
        else if(!strcmp(argv[i],"--inner-family")&&i+1<argc) inner_family=argv[++i];
        else if(!strcmp(argv[i],"--sort")&&i+1<argc) { const char *v=argv[++i]; if(!strcmp(v,"rate")) sort_by_rate=1; else if(!strcmp(v,"dfr")) sort_by_rate=0; else { fputs("--sort must be dfr or rate.\n",stderr); return 2; } }
        else if(!strcmp(argv[i],"--rate-min")&&i+1<argc) { if(!pd(argv[++i],&rate_min)) return 2; }
        else if(!strcmp(argv[i],"--rate-max")&&i+1<argc) { if(!pd(argv[++i],&rate_max)) return 2; }
        else if(!strcmp(argv[i],"--goppa-m")&&i+1<argc) { if(!pu(argv[++i],&mmin)) return 2; mmax=mmin; }
        else if((!strcmp(argv[i],"--goppa-k")||!strcmp(argv[i],"--inner-k"))&&i+1<argc) { if(!pu(argv[++i],&goppa_k)) return 2; }
        else if(!strcmp(argv[i],"--rm-m")&&i+1<argc) { if(!pu(argv[++i],&rm_m)) return 2; hrmm=1; }
        else if(!strcmp(argv[i],"--rm-r")&&i+1<argc) { if(!pu(argv[++i],&rm_r)) return 2; hrmr=1; }
        else if(!strcmp(argv[i],"--rm-repeat")&&i+1<argc) { if(!pu(argv[++i],&rm_repeat)) return 2; hrmrepeat=1; }
        else if(!strcmp(argv[i],"--outer-k")&&i+1<argc) { if(!pu(argv[++i],&Mmin)) return 2; Mmax=Mmin; }
        else if(!strcmp(argv[i],"--outer-k-min")&&i+1<argc) { if(!pu(argv[++i],&Mmin)) return 2; }
        else if(!strcmp(argv[i],"--outer-k-max")&&i+1<argc) { if(!pu(argv[++i],&Mmax)) return 2; }
        else if(!strcmp(argv[i],"--channel-p")&&i+1<argc){if(!pd(argv[++i],&pc))return 2;hpc=1;}
        else if(!strcmp(argv[i],"--target-log2")&&i+1<argc) { const char *s=argv[++i]; if(!strncmp(s,"2^-",3)){double z;if(!pd(s+3,&z)||z<0)return 2;target=-z;}else if(!pd(s,&target)||target>0)return 2;htarget=1;target_max=target; }
        else if(!strcmp(argv[i],"--target-log2-min")&&i+1<argc) { if(!pd(argv[++i],&target_min)||target_min>0)return 2;hmin=1; }
        else if(!strcmp(argv[i],"--target-log2-max")&&i+1<argc) { if(!pd(argv[++i],&target_max)||target_max>0)return 2;hmax=1; }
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
    if(!curve||!hpc||(!htarget&&!(hmin&&hmax))||pc<0.0||pc>0.5||mmin<2||mmin>mmax||mmax>16||
       nmin<2||nmin>nmax||tmin<1||tmin>tmax||top==0||target_min>target_max||
       rate_min<0.0||rate_max>1.0||rate_min>rate_max) {
        fputs("Invalid or missing required parameters.\n",stderr);usage(argv[0]);return 2;
    }
    top_limit=top;
    if(!hmin) target_min=-HUGE_VAL;
    if(!hmax && htarget) target_max=target;
    if(strcmp(inner_family,"goppa") && strcmp(inner_family,"alternant") && strcmp(inner_family,"rm")) { fputs("Inner family must be goppa, alternant or rm.\n",stderr); return 2; }
    if(!strcmp(inner_family,"rm")) {
        if(!hrmm || !hrmr || rm_m<2 || rm_m>16 || rm_r>rm_m || rm_repeat==0 || rm_repeat>65536U/(1U<<rm_m)) { fputs("RM requires --rm-m M (2..16), --rm-r R (0..M), and a valid --rm-repeat.\n",stderr); return 2; }
        mmin=mmax=rm_m; tmin=tmax=rm_r; nmin=nmax=(1U<<rm_m);
    } else if(hrmm || hrmr || hrmrepeat) { fputs("--rm-m/--rm-r/--rm-repeat require --inner-family rm.\n",stderr); return 2; }
    if(!strcmp(curve,"rs")) {
        if(!mo || !no || mo>16 || no>((1U<<mo)-1U)) { fputs("RS requires --outer-m (1..16), --outer-n <= 2^m-1.\n",stderr); return 2; }
        g=0;
        if(Mmin==0) Mmin=1;
        if(Mmax==0 || Mmax>=no) Mmax=no-1U;
    } else if(!strcmp(curve,"hermite")) {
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
    } else if(!strcmp(curve,"suzuki")) {
        unsigned e=0, q0;
        if(!q || q>255U || !is_pow2(q)) { fputs("Suzuki requires --q=2^(2s+1), s>=1 and q^2 <= 65535.\n",stderr); return 2; }
        { unsigned z=q; while(z>1U){z>>=1;++e;} }
        if(e<3U || !(e&1U)) { fputs("Suzuki q exponent must be odd and >=3 (q=8,32,128,...).\n",stderr); return 2; }
        q0=1U<<((e-1U)/2U);
        mo=e; no=q*q; g=q0*(q-1U);
    } else if(!strcmp(curve,"bbgs")) {
        if(!hm||!hn||!hg||!q||!mo||!no||!g) {
            fputs("BBGS requires q, outer-m, outer-n and outer-g.\n",stderr);return 2;
        }
    } else { fputs("Unknown curve family.\n",stderr);return 2; }
    if(mo==0||mo>16||no==0||no>MAX_OUTER||g>=no||nmax>65536U||
       (Mmax&&Mmin>Mmax)) {fputs("Curve or parameter range invalid.\n",stderr);return 2;}
    if(strcmp(curve,"rs")) {
        unsigned field_size=1U<<mo;
        unsigned long long max_points=serre_point_upper(field_size,g);
        /* A Miura C_ab model has exactly one rational point at infinity;
           the evaluation divisor omits it. */
        unsigned long long max_eval=max_points-(strcmp(curve,"miura")==0?1ULL:0ULL);
        if((unsigned long long)no>max_eval) {
            fprintf(stderr,"Impossible evaluation-point count: n=%u exceeds the Serre upper bound %llu for GF(2^%u), genus %u%s.\n",
                    no,max_eval,mo,g,strcmp(curve,"miura")==0?" affine points (one point at infinity omitted)":" rational points");
            return 2;
        }
    }
    if(strcmp(curve,"rs")) {
        if(Mmin==0) Mmin=2U*g;
        if(Mmax==0||Mmax>=no) Mmax=no-1U;
        if(Mmin<=g) Mmin=g+1U;
    }
    if(Mmin>Mmax) {fputs("No valid AG divisor degree range.\n",stderr);return 2;}

    printf("# model=%s-inner+%s-outer, curve=%s, field=GF(2^%u), n_outer=%u, genus=%u\n",inner_family,strcmp(curve,"rs")?"AG":"RS",curve,mo,no,g);
    printf("# accepted_log2_DFR_interval=[%.12g, %.12g]\n",target_min,target_max);
    printf("# accepted_concat_rate_interval=[%.12g, %.12g]\n",rate_min,rate_max);
    puts("# channel_model=iid-BSC with independent inner blocks");
    if(!strcmp(inner_family,"goppa")) {
        puts("# inner_decoder=Patterson-guaranteed-radius abstraction; decoder execution is not simulated");
        puts("# inner_DFR_bound=P[Bin(n_inner,channel_p)>t], using binary Goppa d>=2t+1");
    } else if(!strcmp(inner_family,"alternant")) {
        puts("# inner_decoder=designed-distance strict BDD abstraction; decoder execution is not simulated");
        puts("# inner_DFR_bound=P[Bin(n_inner,channel_p)>floor((d_inner-1)/2)]");
    } else {
        puts("# inner_decoder=RM parent-code strict BDD abstraction; decoder execution is not simulated");
        puts("# inner_DFR_bound=P[Bin(n_inner,channel_p)>floor((d_inner-1)/2)]");
    }
    if(strcmp(curve,"rs")) {
        puts("# outer_decoder=one-point-AG designed-distance strict BDD abstraction; Feng-Rao order-bound decoding is not evaluated");
        puts("# outer_distance_bound=d_outer>=n_outer-M; outer_failure_bound=P[Bin(n_outer,p_inner)>floor((d_outer-1)/2)]");
    } else {
        puts("# outer_decoder=RS strict BDD abstraction; outer_failure_bound=P[Bin(n_outer,p_inner)>floor((d_outer-1)/2)]");
    }
    if(!strcmp(curve,"hermite")) printf("# Hermite: y^%u+y=x^%u, q=%u, n=q^3, g=q(q-1)/2\n",q,q+1U,q);
    if(!strcmp(curve,"miura")) printf("# Miura C_ab: a=%u,b=%u; g=(a-1)(b-1)/2; n and field degree supplied\n",a,b);
    if(!strcmp(curve,"bbgs")) printf("# BBGS: q=%u; n,g,field degree supplied; curve existence/point count not certified\n",q);
    if(!strcmp(curve,"suzuki")) { unsigned e=log2u(q),q0=1U<<((e-1U)/2U); printf("# Suzuki: y^q+y=x^q0(x^q+x), q=%u, q0=%u, n=q^2=%u, g=q0(q-1)=%u\n",q,q0,no,g); }
    if(!strcmp(curve,"rs")) printf("# RS/GRS: GF(2^%u), n=%u, k searched in [%u,%u], d=n-k+1\n",mo,no,Mmin,Mmax);
    puts("rank,inner_family,m,n,t,k_lower,k_inner_selected,k_inner_min_required,d_inner_lower,outer_family,outer_curve,outer_m,n_outer,g,M_or_k,k_outer,d_outer_lower,concat_n_bits,concat_k_selected,concat_d_lower,log2_DFR_upper,rate,rm_repeat");
    for(unsigned mi=mmin;mi<=mmax&&!stopped;++mi) {
        unsigned maxfield=(1U<<mi);
        unsigned ni_last=nmax<maxfield?nmax:maxfield;
        for(unsigned ni=nmin;ni<=ni_last&&!stopped;++ni) {
            for(unsigned ti=tmin;ti<=tmax&&!stopped;++ti) {
                unsigned long long mt=(unsigned long long)mi*ti;
                unsigned long long ki;
                unsigned di, radius, selected_k, inner_n=ni;
                double lp;
                if(!strcmp(inner_family,"rm")) {
                    unsigned j, comb=1U, dim=1U;
                    if(ni!=maxfield || ti>mi) continue;
                    for(j=1U;j<=ti;++j) {
                        comb=(comb*(mi-j+1U))/j;
                        dim+=comb;
                    }
                    ki=dim;
                    inner_n=ni*rm_repeat;
                    di=(1U<<(mi-ti))*rm_repeat;
                } else {
                    if(ti>(!strcmp(inner_family,"goppa")?(ni-1U)/2U:ni-1U)) continue;
                    if(mt>=ni || ni>(1U<<mi)-(unsigned)ti) continue;
                    ki=(unsigned long long)ni-mt;
                    di=!strcmp(inner_family,"goppa")?2U*ti+1U:ti+1U;
                }
                radius=(di-1U)/2U;
                /* Default to the smallest inner dimension that can carry one outer symbol. */
                selected_k=goppa_k?goppa_k:mo;
                if(selected_k>ki || selected_k<mo) continue;
                lp=binom_tail(inner_n,radius,pc);
                for(unsigned M=Mmin;M<=Mmax;++M) {
                    unsigned ko,d;
                    if(!strcmp(curve,"rs")) { ko=M; d=no-ko+1U; }
                    else { ko=M+1U-g; d=no-M; }
                    Result r;
                    if(ko==0||ko>no||d<1||d>no-ko+1U) continue;
                    if(tests>=MAX_TESTS||(unsigned long)no*d>MAX_CELLS-cells){stopped=1;break;}
                    ++tests; cells+=(unsigned long)no*d;
                    r.mi=mi;r.ni=inner_n;r.t=ti;r.repeat=(!strcmp(inner_family,"rm"))?rm_repeat:1U;r.ki=(unsigned)ki;r.ksi=selected_k;r.di=di;r.radius=radius;r.mo=mo;r.no=no;
                    r.M=M;r.ko=ko;r.d=d;r.logdfr=outer_tail(no,d,lp);
                    if(!add_result(r)){stopped=1;break;}
                }
            }
        }
    }
    if(nresults>1U) qsort(results,nresults,sizeof(results[0]),cmp_result);
    for(i=0;i<(int)nresults&&i<(int)top;++i) {
        Result *r=&results[i];
        printf("%d,%s,%u,%u,%u,%u,%u,%u,>=%u,%s,%s,%u,%u,%u,%u,%u,>=%u,%u,%u,%u,%.12g,%.12g,%u\n",
          i+1,inner_family,r->mi,r->ni,r->t,r->ki,r->ksi,r->mo,r->di,strcmp(curve,"rs")?"AG":"RS",curve,r->mo,r->no,g,r->M,r->ko,r->d,
          r->ni*r->no,r->mo*r->ko,r->di*r->d,r->logdfr,
          result_rate(r),r->repeat);
    }
    fprintf(stderr,"tested=%lu candidates_meeting_all_constraints=%u displayed=%u\n",tests,nresults,nresults<top?nresults:top);
    if(stopped) fputs("Search stopped at safety/result limit; narrow the parameter ranges.\n",stderr);
    if(!nresults) puts("# no candidates met the target");
    if(!strcmp(curve,"miura")||!strcmp(curve,"bbgs"))
        puts("# NOTE: caller-supplied curve n,g/field parameters are not independently certified.");
    puts("# DFR is a conservative guarantee-radius upper bound under iid independent blocks; it is not a measured decoder failure rate.");
    puts("# Goppa mode uses Patterson's guaranteed correction radius t, not a simulated Patterson decoder or its beyond-radius behavior.");
    puts("# AG mode uses the one-point designed-distance lower bound n-M and strict BDD; Feng-Rao order-bound improvements require semigroup data and are not included.");
    puts("# Default inner dimension is m_outer, using a binary subcode (not coordinate shortening); existence of the chosen embedding is assumed.");
    if(!strcmp(inner_family,"rm")) {
        if(rm_repeat==1U) puts("# RM inner: exact parameters [2^m, sum_{j=0}^r C(m,j), 2^(m-r)]; parent-code BDD radius with subcode-membership check assumed.");
        else puts("# RM inner: repeated exact parameters [repeat*2^m, sum_{j=0}^r C(m,j), repeat*2^(m-r)]; parent-code BDD radius with subcode-membership check assumed.");
    }
    puts("# No codewords or finite-field objects are constructed; Miura/BBGS curve inputs are not independently certified.");
    return stopped?1:0;
}
