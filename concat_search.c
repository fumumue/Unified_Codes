/*
 * concat_search.c - theoretical reverse design for two-level concatenated codes.
 * C99. Inner families: binary Goppa, binary alternant, binary Reed-Muller.
 * Outer families: shortened RS over GF(2^s), one-point Hermitian AG codes.
 *
 * Model: iid BSC errors in each binary inner block; inner strict BDD using
 * a proven distance lower bound; iid inner-block failures; outer strict BDD.
 * All reported DFRs are conservative upper bounds under these assumptions.
 * No code construction, finite-field arithmetic, or decoder implementation.
 */
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LN2 0.69314718055994530942
#define MAX_KEEP 100
#define MAX_INNERS 512

typedef struct {
    char family[16];
    unsigned n, k, d, m, order;
    double log_fail;
} Inner;
typedef struct {
    char inner[16], outer[16];
    unsigned ni, ki, di, im, ip;
    unsigned no, ko, do_;
    unsigned symbits;
    double rate, logdfr;
} Candidate;

static double ladd(double a, double b)
{
    double h, l, z;
    if (a == -HUGE_VAL) return b;
    if (b == -HUGE_VAL) return a;
    h = a > b ? a : b; l = a < b ? a : b; z = l-h;
    if (z < -60.0) return h;
    return h + log1p(exp(z*LN2))/LN2;
}
static int parse_u(const char *s, unsigned *v)
{
    char *e; unsigned long x;
    errno=0; x=strtoul(s,&e,10);
    if(errno||e==s||*e||x>0xffffffffUL) return 0;
    *v=(unsigned)x; return 1;
}
static int parse_d(const char *s, double *v)
{
    char *e; double x;
    errno=0; x=strtod(s,&e);
    if(errno||e==s||*e||!isfinite(x)) return 0;
    *v=x; return 1;
}
static double log_choose(unsigned n, unsigned k)
{
    if(k>n) return -HUGE_VAL;
    return (lgamma((double)n+1.0)-lgamma((double)k+1.0)
          -lgamma((double)(n-k)+1.0))/LN2;
}
/* All strict-BDD binomial tails P[X>t], t=0..n, in O(n). */
static void binom_tails(unsigned n,double logp,double *tails)
{
    double *prob,lp,lq,sum=-HUGE_VAL;
    unsigned j;
    prob=(double *)malloc(((size_t)n+1U)*sizeof(double));
    if(!prob) {
        for(j=0;j<=n;++j) tails[j]=NAN;
        return;
    }
    if(logp>=0.0) {
        for(j=0;j<n;++j) tails[j]=0.0;
        tails[n]=-HUGE_VAL;
        free(prob);
        return;
    }
    if(logp==-HUGE_VAL) {
        for(j=0;j<=n;++j) prob[j]=(j==0U)?0.0:-HUGE_VAL;
    } else {
        lp=logp;
        lq=(logp < -1070.0)?0.0:log1p(-exp2(logp))/LN2;
        prob[0]=(double)n*lq;
        for(j=0;j<n;++j)
            prob[j+1U]=prob[j]+log((double)(n-j)/(double)(j+1U))/LN2+lp-lq;
    }
    tails[n]=-HUGE_VAL;
    for(j=n;j>0U;--j) {
        sum=ladd(sum,prob[j]);
        tails[j-1U]=sum>0.0?0.0:sum;
    }
    free(prob);
}
/* Single inner-code tail, also used for the reported inner bound. */
static double binom_tail(unsigned n,unsigned t,double p)
{
    double *v,answer;
    if(t>=n||p==0.0) return -HUGE_VAL;
    if(p>=1.0) return 0.0;
    v=(double *)malloc(((size_t)n+1U)*sizeof(double));
    if(!v) return NAN;
    binom_tails(n,log2(p),v);
    answer=v[t];
    free(v);
    return answer;
}
static int add_inner(Inner *a,unsigned *count,const char *name,
                     unsigned n,unsigned k,unsigned d,unsigned m,unsigned order,
                     double p)
{
    Inner *x;
    if(k==0||k>n||d==0||d>n||*count>=MAX_INNERS) return 0;
    x=&a[(*count)++];
    snprintf(x->family,sizeof(x->family),"%s",name);
    x->n=n;x->k=k;x->d=d;x->m=m;x->order=order;
    x->log_fail=binom_tail(n,(d-1U)/2U,p);
    if(isnan(x->log_fail)) { --*count; return 0; }
    return 1;
}
static void keep_candidate(Candidate *best,unsigned *count,unsigned top,
                           const Candidate *c)
{
    unsigned i,pos;
    for(pos=0;pos<*count;++pos)
        if(c->rate>best[pos].rate ||
          (c->rate==best[pos].rate && c->logdfr<best[pos].logdfr)) break;
    if(pos>=top) return;
    for(i=*count<top?*count:top-1U;i>pos;--i) best[i]=best[i-1U];
    best[pos]=*c;
    if(*count<top) ++*count;
}
static void usage(const char *p)
{
    printf("Usage: %s [options]\n",p);
    puts("  --channel-p P       BSC bit error probability (default 0.001)\n"
         "  --target-dfr B      Require DFR <= 2^-B (default 128)\n"
         "  --rate-min R        Minimum concatenated rate (default 0.40)\n"
         "  --rate-max R        Maximum concatenated rate (default 0.50)\n"
         "  --inner-family F    all|goppa|alternant|rm (default all)\n"
         "  --outer-family F    all|rs|hermitian (default all)\n"
         "  --top N             Number of candidates (1..100, default 20)\n"
         "  --help              Show this help\n\n"
         "Inner distance bounds: binary Goppa d>=2t+1, alternant d>=r+1,\n"
         "RM(r,m) exact d=2^(m-r). Outer: shortened RS d=n-k+1;\n"
         "Hermitian one-point AG: n=q^3, g=q(q-1)/2, d>=n-a,\n"
         "k>=a+1-g for a>2g-2. Results are theoretical bounds, not benchmarks.");
}
int main(int argc,char **argv)
{
    double p=0.001,rmin=0.40,rmax=0.50;
    unsigned target=128,top=20,ni_count=0,i,count=0;
    const char *ifam="all",*ofam="all";
    Inner ins[MAX_INNERS];
    Candidate best[MAX_KEEP];
    int a;
    for(a=1;a<argc;++a) {
        if(!strcmp(argv[a],"--help")||!strcmp(argv[a],"-h")){usage(argv[0]);return 0;}
        if(!strcmp(argv[a],"--channel-p")&&a+1<argc) {
            if(!parse_d(argv[++a],&p)) return 2;
        } else if(!strcmp(argv[a],"--rate-min")&&a+1<argc) {
            if(!parse_d(argv[++a],&rmin)) return 2;
        } else if(!strcmp(argv[a],"--rate-max")&&a+1<argc) {
            if(!parse_d(argv[++a],&rmax)) return 2;
        } else if(!strcmp(argv[a],"--target-dfr")&&a+1<argc) {
            if(!parse_u(argv[++a],&target)) return 2;
        } else if(!strcmp(argv[a],"--top")&&a+1<argc) {
            if(!parse_u(argv[++a],&top)) return 2;
        } else if(!strcmp(argv[a],"--inner-family")&&a+1<argc) {
            ifam=argv[++a];
        } else if(!strcmp(argv[a],"--outer-family")&&a+1<argc) {
            ofam=argv[++a];
        } else {fprintf(stderr,"Unknown/incomplete option: %s\n",argv[a]);return 2;}
    }
    if(!(p>0.0&&p<0.5)||target==0||target>10000||rmin<0.0||
       rmax>1.0||rmin>rmax||top==0||top>MAX_KEEP||
       (strcmp(ifam,"all")&&strcmp(ifam,"goppa")&&strcmp(ifam,"alternant")&&strcmp(ifam,"rm"))||
       (strcmp(ofam,"all")&&strcmp(ofam,"rs")&&strcmp(ofam,"hermitian"))) {
        fputs("Invalid option range or family name.\n",stderr);return 2;
    }

    /* Binary Goppa and alternant lower bounds, m=4..10. */
    for(i=4;i<=10;++i) {
        unsigned n=1U<<i,t;
        if(!strcmp(ifam,"all")||!strcmp(ifam,"goppa"))
            for(t=1;t<=20&&i*t<n;++t)
                add_inner(ins,&ni_count,"Goppa",n-(t==1U?1U:0U),
                   n-(t==1U?1U:0U)-i*t,2U*t+1U,i,t,p);
        if(!strcmp(ifam,"all")||!strcmp(ifam,"alternant"))
            for(t=1;t<=24&&i*t<n;++t)
                add_inner(ins,&ni_count,"Alternant",n,n-i*t,t+1U,i,t,p);
    }
    /* Reed-Muller RM(r,m), m=3..12, 0<=r<m. */
    if(!strcmp(ifam,"all")||!strcmp(ifam,"rm")) {
        unsigned m,r;
        for(m=3;m<=12;++m) for(r=0;r<m;++r) {
            unsigned n=1U<<m,k=0,h;
            for(h=0;h<=r;++h) {
                unsigned c=1U,v;
                for(v=1;v<=h;++v)c=c*(m-v+1U)/v;
                k+=c;
            }
            add_inner(ins,&ni_count,"RM",n,k,1U<<(m-r),m,r,p);
        }
    }

    printf("Reverse concatenated-code search\n");
    printf("Model: iid BSC(p=%.9g), inner/outer strict BDD, independent blocks\n",p);
    printf("Requirement: log2(DFR) <= -%u; rate in [%.6g, %.6g]\n",target,rmin,rmax);
    printf("Inner families: %s; outer families: %s; inner candidates: %u\n",ifam,ofam,ni_count);
    puts("rank,inner_family,inner_n,inner_k_lower,inner_k_used,inner_d_lower,inner_t,inner_m,inner_order,outer_family,outer_n,outer_k_lower,outer_d_lower,outer_t,symbol_bits,total_bits,message_bits,rate,log2_inner_fail,log2_DFR");

    for(i=0;i<ni_count;++i) {
        const Inner *in=&ins[i];
        unsigned s;
        double *outer_tails;
        /* RS over GF(2^s), s=2..8, shortened length <= 2^s-1. */
        if(!strcmp(ofam,"all")||!strcmp(ofam,"rs")) for(s=2;s<=8;++s) {
            unsigned no,ko,maxn=(1U<<s)-1U;
            if(in->k<s) continue;
            for(no=2;no<=maxn;++no) {
                unsigned min_ko=(unsigned)ceil(rmin*(double)in->n*(double)no/(double)s);
                unsigned max_ko=(unsigned)floor(rmax*(double)in->n*(double)no/(double)s);
                if(min_ko<1U) min_ko=1U;
                if(max_ko>=no) max_ko=no-1U;
                if(min_ko>max_ko) continue;
                outer_tails=(double *)malloc(((size_t)no+1U)*sizeof(double));
                if(!outer_tails) { fputs("Out of memory in RS search.\n",stderr); return 1; }
                binom_tails(no,in->log_fail,outer_tails);
                if(isnan(outer_tails[0])) {
                    free(outer_tails);
                    fputs("Out of memory in binomial DP.\\n",stderr);
                    return 1;
                }
                for(ko=min_ko;ko<=max_ko;++ko) {
                    unsigned d=no-ko+1U,t=(d-1U)/2U;
                    double ld=outer_tails[t];
                    double rate=(double)ko*(double)s/((double)in->n*(double)no);
                    Candidate c;
                    if(ld>-(double)target) continue;
                    memset(&c,0,sizeof(c));
                    snprintf(c.inner,sizeof(c.inner),"%s",in->family);
                    strcpy(c.outer,"RS");
                    c.ni=in->n;c.ki=in->k;c.di=in->d;c.im=in->m;c.ip=in->order;
                    c.no=no;c.ko=ko;c.do_=d;c.symbits=s;c.rate=rate;c.logdfr=ld;
                    keep_candidate(best,&count,top,&c);
                }
                free(outer_tails);
            }
        }
        /* Hermitian curve over GF(q^2), q=2,4,8. */
        if(!strcmp(ofam,"all")||!strcmp(ofam,"hermitian")) {
            unsigned q;
            for(q=2;q<=8;q*=2) {
                unsigned no=q*q*q,g=q*(q-1U)/2U,symbits=2U*(unsigned)(q==2?1:q==4?2:3);
                unsigned deg;
                if(in->k<symbits) continue;
                outer_tails=(double *)malloc(((size_t)no+1U)*sizeof(double));
                if(!outer_tails) { fputs("Out of memory in Hermitian search.\n",stderr); return 1; }
                binom_tails(no,in->log_fail,outer_tails);
                if(isnan(outer_tails[0])) {
                    free(outer_tails);
                    fputs("Out of memory in binomial DP.\\n",stderr);
                    return 1;
                }
                for(deg=2U*g-1U;deg<no;++deg) {
                    unsigned ko=deg+1U-g,d=no-deg,t=(d-1U)/2U;
                    double ld=outer_tails[t];
                    double rate=(double)ko*(double)symbits/((double)in->n*(double)no);
                    Candidate c;
                    if(ko==0||rate<rmin||rate>rmax||ld>-(double)target) continue;
                    memset(&c,0,sizeof(c));
                    snprintf(c.inner,sizeof(c.inner),"%s",in->family);
                    strcpy(c.outer,"Hermitian-AG");
                    c.ni=in->n;c.ki=in->k;c.di=in->d;c.im=in->m;c.ip=in->order;
                    c.no=no;c.ko=ko;c.do_=d;c.symbits=symbits;c.rate=rate;c.logdfr=ld;
                    keep_candidate(best,&count,top,&c);
                }
                free(outer_tails);
            }
        }
    }
    if(!count) {
        puts("No candidate met all constraints.");
        puts("Try a lower --channel-p, a wider rate interval, or a smaller --target-dfr.");
        return 1;
    }
    for(i=0;i<count;++i) {
        const Candidate *c=&best[i];
        printf("%u,%s,%u,%u,%u,%u,%u,%u,%u,%s,%u,%u,%u,%u,%u,%u,%u,%.9g,%.9f,%.9f\n",
          i+1,c->inner,c->ni,c->ki,c->symbits,c->di,(c->di-1U)/2U,c->im,c->ip,c->outer,c->no,c->ko,c->do_,
          (c->do_-1U)/2U,c->symbits,c->ni*c->no,c->ko*c->symbits,c->rate,
          binom_tail(c->ni,(c->di-1U)/2U,p),c->logdfr);
    }
    printf("Displayed %u candidate(s), sorted by rate descending.\n",count);
    puts("Caution: DFR is an upper bound only under the stated iid BSC and strict-BDD assumptions. Goppa/alternant/AG dimensions use lower bounds; no finite-field instance, encoder, decoder, or target-machine memory/runtime is constructed or measured.");
    return 0;
}
