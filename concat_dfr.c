/*
 * concat_dfr.c - generic two-level concatenated-code DFR calculator.
 * C99; no assumptions about RM/RS/BCH/Goppa/AG code families.
 *
 * Outer BDD succeeds iff 2*errors + erasures < d_out.
 * The outer DFR is exact for iid inner-block outcomes. In BSC/inner-BDD
 * mode, patterns beyond the guaranteed inner radius are all counted as
 * failures, so the concatenated result is a conservative upper bound.
 */
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LN2 0.69314718055994530942
#define MAX_INNER_N 1000000U
#define MAX_OUTER_N 65535U
#define MAX_DP_CELLS 100000000UL

static double ladd(double a, double b)
{
    double h, l, z;
    if (a == -HUGE_VAL) return b;
    if (b == -HUGE_VAL) return a;
    h = a > b ? a : b; l = a > b ? b : a; z = l - h;
    if (z < -60.0) return h;
    return h + log(1.0 + exp(z * LN2)) / LN2;
}
static int pu(const char *s, unsigned *v)
{
    char *e; unsigned long x;
    errno = 0; x = strtoul(s, &e, 10);
    if (errno || e == s || *e || x > 0xffffffffUL) return 0;
    *v = (unsigned)x; return 1;
}
static int pp(const char *s, double *v)
{
    char *e; double x;
    errno = 0; x = strtod(s, &e);
    if (errno || e == s || *e || !(x >= 0.0 && x <= 1.0)) return 0;
    *v = x; return 1;
}

/* Direct upper-tail sum avoids cancellation when the CDF is near one. */
static double binom_tail_log2(unsigned n, unsigned t, double p)
{
    unsigned j;
    double lp, lq, term, sum;
    if (t >= n || p == 0.0) return -HUGE_VAL;
    if (p == 1.0) return 0.0;
    lp = log(p) / LN2; lq = log(1.0-p) / LN2;
    term = n * lq;
    for (j=0; j<=t; ++j)
        term += log((double)(n-j)/(double)(j+1U))/LN2 + lp-lq;
    sum = term;
    for (j=t+1U; j<n; ++j) {
        term += log((double)(n-j)/(double)(j+1U))/LN2 + lp-lq;
        sum = ladd(sum, term);
    }
    return sum > 0.0 ? 0.0 : sum;
}

/* ML pairwise union bound from a binary linear code's weight enumerator. */
static double binom_ge_log2(unsigned n, unsigned first, double p)
{
    unsigned j;
    double lp, lq, term, sum;
    if (first > n || p == 0.0) return -HUGE_VAL;
    if (p == 1.0) return 0.0;
    lp=log(p)/LN2; lq=log(1.0-p)/LN2;
    term=n*lq;
    for(j=0;j<first;++j)
        term += log((double)(n-j)/(double)(j+1U))/LN2 + lp-lq;
    sum=term;
    for(j=first;j<n;++j) {
        term += log((double)(n-j)/(double)(j+1U))/LN2 + lp-lq;
        sum=ladd(sum,term);
    }
    return sum>0.0?0.0:sum;
}
static double weight_enum_union_log2(const char *path, unsigned n,
                                     double p, unsigned *dmin)
{
    FILE *fp;
    char line[256], *q;
    unsigned w, previous=0;
    double count, sum=-HUGE_VAL;
    *dmin=0;
    if(p>0.5) return NAN;
    fp=fopen(path,"r");
    if(!fp) return NAN;
    while(fgets(line,sizeof(line),fp)) {
        q=line;
        while(isspace((unsigned char)*q)) ++q;
        if(*q==0 || *q=='#') continue;
        if(sscanf(q,"%u %lf",&w,&count)!=2 || w==0 || w>n ||
           !(count>=1.0) || floor(count)!=count || !isfinite(count) || w<=previous) {
            fclose(fp); return NAN;
        }
        if(*dmin==0) *dmin=w;
        previous=w;
        sum=ladd(sum,log(count)/LN2+binom_ge_log2(w,(w+1U)/2U,p));
    }
    if(ferror(fp)) { fclose(fp); return NAN; }
    fclose(fp);
    return sum>0.0?0.0:sum;
}

/* Log-domain DP, O(n*d) time and O(d) memory. */
static double outer_log2(unsigned n, unsigned d, double lpe, double lps)
{
    double *a, *b, pe, ps, pok, le=lpe, ls=lps, lk, fail=-HUGE_VAL;
    unsigned i,s;
    pe = lpe == -HUGE_VAL ? 0.0 : exp(lpe*LN2);
    ps = lps == -HUGE_VAL ? 0.0 : exp(lps*LN2);
    pok = 1.0-pe-ps;
    if (pok < 0.0) return NAN;
    lk = pok == 0.0 ? -HUGE_VAL : log(pok)/LN2;
    a=(double *)malloc((size_t)d*sizeof(double));
    b=(double *)malloc((size_t)d*sizeof(double));
    if (!a || !b) { free(a); free(b); return NAN; }
    for(s=0;s<d;++s) a[s]=-HUGE_VAL;
    a[0]=0.0;
    for(i=0;i<n;++i) {
        double nf=fail;
        for(s=0;s<d;++s) b[s]=-HUGE_VAL;
        for(s=0;s<d;++s) if(a[s]!=-HUGE_VAL) {
            if(lk!=-HUGE_VAL) b[s]=ladd(b[s],a[s]+lk);
            if(ls!=-HUGE_VAL) {
                if(s+1U<d) b[s+1U]=ladd(b[s+1U],a[s]+ls);
                else nf=ladd(nf,a[s]+ls);
            }
            if(le!=-HUGE_VAL) {
                if(s+2U<d) b[s+2U]=ladd(b[s+2U],a[s]+le);
                else nf=ladd(nf,a[s]+le);
            }
        }
        fail=nf;
        { double *q=a; a=b; b=q; }
    }
    free(a); free(b); return fail;
}

typedef struct {
    unsigned in, id, on, ok, od;
    unsigned im, it, om; /* family-specific parameters: inner GF degree, t, AG divisor degree */
    double logd;
} Candidate;

#define MAX_SEARCH_TESTS 1000000UL
#define MAX_SEARCH_CELLS 100000000UL
#define MAX_SEARCH_RESULTS 10000UL
static unsigned long search_tests, search_cells;
static Candidate *search_results;
static size_t search_count, search_cap;

static int cmp_candidate(const void *aa, const void *bb)
{
    const Candidate *a=(const Candidate *)aa, *b=(const Candidate *)bb;
    if(a->logd < b->logd) return -1;
    if(a->logd > b->logd) return 1;
    if(a->in != b->in) return a->in < b->in ? -1 : 1;
    if(a->on != b->on) return a->on < b->on ? -1 : 1;
    if(a->im != b->im) return a->im < b->im ? -1 : 1;
    if(a->it != b->it) return a->it < b->it ? -1 : 1;
    if(a->om != b->om) return a->om < b->om ? -1 : 1;
    return 0;
}

static int add_candidate(unsigned in,unsigned id,unsigned on,unsigned ok,
                         unsigned od,double logd,double target)
{
    Candidate *q;
    if(logd > target) return 1;
    if(search_count >= MAX_SEARCH_RESULTS) return 0;
    if(search_count == search_cap) {
        size_t nc=search_cap ? search_cap*2U : 256U;
        if(nc > MAX_SEARCH_RESULTS) nc=MAX_SEARCH_RESULTS;
        q=(Candidate *)realloc(search_results,nc*sizeof(*q));
        if(!q) return 0;
        search_results=q; search_cap=nc;
    }
    search_results[search_count].in=in;
    search_results[search_count].id=id;
    search_results[search_count].on=on;
    search_results[search_count].ok=ok;
    search_results[search_count].od=od;
    search_results[search_count].im=0;
    search_results[search_count].it=0;
    search_results[search_count].om=0;
    search_results[search_count].logd=logd;
    ++search_count;
    return 1;
}

static int run_search(unsigned imin,unsigned imax,unsigned idmin,unsigned idmax,
                      unsigned omin,unsigned omax,unsigned okmin,unsigned okmax,
                      unsigned odmin,unsigned odmax,double pc,double target,
                      unsigned top)
{
    unsigned in,id,on,ok,od,shown;
    int stopped=0;
    for(in=imin;in<=imax && !stopped;++in) {
        for(id=idmin;id<=idmax && id<=in && !stopped;++id) {
            double li=binom_tail_log2(in,(id-1U)/2U,pc);
            for(on=omin;on<=omax && !stopped;++on) {
                for(ok=okmin;ok<=okmax && ok<=on && !stopped;++ok) {
                    unsigned maxd=on-ok+1U;
                    unsigned last=odmax<maxd?odmax:maxd;
                    for(od=odmin;od<=last;++od) {
                        double ld;
                        if(search_tests >= MAX_SEARCH_TESTS ||
                           (unsigned long)on*(unsigned long)od >
                           MAX_SEARCH_CELLS-search_cells) { stopped=1; break; }
                        ++search_tests;
                        search_cells += (unsigned long)on*(unsigned long)od;
                        ld=outer_log2(on,od,li,-HUGE_VAL);
                        if(isnan(ld) || !add_candidate(in,id,on,ok,od,ld,target)) {
                            stopped=1; break;
                        }
                    }
                }
            }
        }
        if(in==UINT_MAX) break;
    }
    if(search_count>1)
        qsort(search_results,search_count,sizeof(*search_results),cmp_candidate);
    printf("Search model: BSC + inner strict BDD upper bound + outer strict BDD.\n");
    printf("Target: log2(DFR) <= %.12g; tested=%lu; DP cells=%lu\n",
           target,search_tests,search_cells);
    puts("NOTE: n,k,d tuples are abstract candidates. The program does not prove that a code with each tuple exists.");
    puts("rank  inner(n,d)  outer(n,k,d)  log2(DFR upper bound)");
    shown=0;
    for(size_t j=0;j<search_count && shown<top;++j) {
        Candidate *c=&search_results[j];
        printf("%4u  (%u,%u)      (%u,%u,%u)   %.12g\n",
               shown+1U,c->in,c->id,c->on,c->ok,c->od,c->logd);
        ++shown;
    }
    if(search_count==0) puts("No candidates met the target within the requested ranges.");
    else printf("Candidates meeting target: %lu (displayed %u)\n",
                (unsigned long)search_count,shown);
    if(stopped) puts("Search stopped at the safety limit; narrow the parameter ranges to complete the search.");
    free(search_results); search_results=NULL; search_count=search_cap=0;
    return stopped ? 1 : 0;
}


static int run_search_prob(unsigned omin,unsigned omax,unsigned okmin,unsigned okmax,
                           unsigned odmin,unsigned odmax,double pe,double ps,
                           double target,unsigned top)
{
    unsigned on,ok,od,shown;
    double lpe=pe==0.0?-HUGE_VAL:log(pe)/LN2;
    double lps=ps==0.0?-HUGE_VAL:log(ps)/LN2;
    int stopped=0;
    for(on=omin;on<=omax && !stopped;++on) {
        for(ok=okmin;ok<=okmax && ok<=on && !stopped;++ok) {
            unsigned maxd=on-ok+1U;
            unsigned last=odmax<maxd?odmax:maxd;
            for(od=odmin;od<=last;++od) {
                double ld;
                if(search_tests >= MAX_SEARCH_TESTS ||
                   (unsigned long)on*(unsigned long)od >
                   MAX_SEARCH_CELLS-search_cells) { stopped=1; break; }
                ++search_tests;
                search_cells += (unsigned long)on*(unsigned long)od;
                ld=outer_log2(on,od,lpe,lps);
                if(isnan(ld) || !add_candidate(0,0,on,ok,od,ld,target)) {
                    stopped=1; break;
                }
            }
        }
        if(on==UINT_MAX) break;
    }
    if(search_count>1)
        qsort(search_results,search_count,sizeof(*search_results),cmp_candidate);
    printf("Search model: supplied iid inner error/erasure probabilities + outer strict BDD.\n");
    printf("Inner p_error=%.12g, p_erasure=%.12g\n",pe,ps);
    printf("Target: log2(DFR) <= %.12g; tested=%lu; DP cells=%lu\n",
           target,search_tests,search_cells);
    puts("NOTE: outer (n,k,d) tuples are abstract candidates; code existence is not verified.");
    puts("rank  inner model       outer(n,k,d)  log2(DFR)");
    shown=0;
    for(size_t j=0;j<search_count && shown<top;++j) {
        Candidate *c=&search_results[j];
        printf("%4u  given p_e,p_s     (%u,%u,%u)   %.12g\n",
               shown+1U,c->on,c->ok,c->od,c->logd);
        ++shown;
    }
    if(search_count==0) puts("No candidates met the target within the requested ranges.");
    else printf("Candidates meeting target: %lu (displayed %u)\n",
                (unsigned long)search_count,shown);
    if(stopped) puts("Search stopped at the safety limit; narrow the parameter ranges to complete the search.");
    free(search_results); search_results=NULL; search_count=search_cap=0;
    return stopped ? 1 : 0;
}

/*
 * Family-aware first adapter: binary alternant inner code over GF(2^m_i)
 * concatenated with a one-point AG outer code.
 *
 * The inner alternant code has designed distance >= 2t+1 and binary
 * dimension k_i >= n_i - 2*m_i*t.  We require this lower bound to be at
 * least the outer symbol size m_o, so the concatenation is dimension-safe.
 *
 * For the AG outer code, the caller supplies n (rational evaluation points)
 * and genus g from a curve construction already checked elsewhere.  The
 * one-point FR-VOTE construction in unified_codes uses k=M+1-g and designed
 * distance >= M-2g+2.  This routine does not independently prove that the
 * supplied (field,n,g) comes from an existing curve.
 *
 * DFR is a conservative bound: inner errors beyond t are counted as block
 * failures, then a strict outer BDD is applied to iid block outcomes.
 */
static int add_ag_candidate(unsigned in,unsigned im,unsigned it,
                            unsigned on,unsigned ok,unsigned od,unsigned om,
                            double logd,double target)
{
    Candidate *q;
    if(logd > target) return 1;
    if(search_count >= MAX_SEARCH_RESULTS) return 0;
    if(search_count == search_cap) {
        size_t nc=search_cap ? search_cap*2U : 256U;
        if(nc > MAX_SEARCH_RESULTS) nc=MAX_SEARCH_RESULTS;
        q=(Candidate *)realloc(search_results,nc*sizeof(*q));
        if(!q) return 0;
        search_results=q; search_cap=nc;
    }
    q=&search_results[search_count++];
    q->in=in; q->id=2U*it+1U; q->on=on; q->ok=ok; q->od=od;
    q->im=im; q->it=it; q->om=om; q->logd=logd;
    return 1;
}

static int run_search_alternant_ag(unsigned imin,unsigned imax,
                                   unsigned nmin,unsigned nmax,
                                   unsigned tmin,unsigned tmax,
                                   unsigned outer_m,unsigned outer_n,
                                   unsigned genus,unsigned Mmin,unsigned Mmax,
                                   double pc,double target,unsigned top,
                                   const char *curve_name)
{
    unsigned mi,ni,ti,M,shown;
    int stopped=0;
    unsigned long long kinner;
    if(Mmin==0) Mmin=(genus==0)?1U:(2U*genus);
    if(Mmax==0 || Mmax>=outer_n) Mmax=outer_n-1U;
    if(imin<1 || imax>12 || imin>imax || imin!=outer_m ||
       imax!=outer_m || nmin<2 || nmin>nmax ||
       tmin<1 || tmin>tmax || outer_m<1 || outer_m>12 ||
       outer_n<1 || outer_n>MAX_OUTER_N || genus>outer_n/2U ||
       Mmin<(genus==0?1U:2U*genus) || Mmin>Mmax ||
       Mmin>=outer_n || pc>0.5) {
        fputs("Invalid alternant/AG search ranges. Require inner m=1..12, "
              "outer m=1..12, and valid positive lengths/t.\n",stderr);
        return 2;
    }
    for(mi=imin;mi<=imax && !stopped;++mi) {
        unsigned field_max=(1U<<mi)-1U;
        unsigned nlast=nmax<field_max?nmax:field_max;
        for(ni=nmin;ni<=nlast && !stopped;++ni) {
            for(ti=tmin;ti<=tmax && ti<=(ni-1U)/2U && !stopped;++ti) {
                kinner=(unsigned long long)ni-
                       2ULL*(unsigned long long)mi*(unsigned long long)ti;
                if(kinner < outer_m) continue;
                {
                    double li=binom_tail_log2(ni,ti,pc);
                    for(M=Mmin;M<=Mmax;++M) {
                        unsigned ok=M+1U-genus;
                        unsigned od=M-2U*genus+2U;
                        double ld;
                        if(ok==0 || ok>outer_n || od==0 ||
                           od>outer_n-ok+1U) continue;
                        if(search_tests>=MAX_SEARCH_TESTS ||
                           (unsigned long)outer_n*(unsigned long)od >
                           MAX_SEARCH_CELLS-search_cells) {
                            stopped=1; break;
                        }
                        ++search_tests;
                        search_cells+=(unsigned long)outer_n*(unsigned long)od;
                        ld=outer_log2(outer_n,od,li,-HUGE_VAL);
                        if(isnan(ld) ||
                           !add_ag_candidate(ni,mi,ti,outer_n,ok,od,M,
                                             ld,target)) {
                            stopped=1; break;
                        }
                    }
                }
            }
            if(ni==UINT_MAX) break;
        }
    }
    if(search_count>1)
        qsort(search_results,search_count,sizeof(*search_results),cmp_candidate);
    puts("Search model: binary alternant inner BDD + one-point AG outer strict BDD.");
    printf("Outer AG input: curve=%s, GF(2^%u), n=%u evaluation points, genus g=%u; "
           "M range=%u..%u\n",curve_name,outer_m,outer_n,genus,Mmin,Mmax);
    printf("Channel: BSC p=%.12g; target log2(DFR upper bound) <= %.12g\n",
           pc,target);
    printf("Tested=%lu; DP cells=%lu\n",search_tests,search_cells);
    puts("Inner dimension check: k_inner >= n_inner - 2*m_inner*t >= m_outer.");
    puts("Current Unified_Codes AG concatenation adapter uses the same GF(2^m) degree inside and outside.");
    puts("AG parameters: k_outer=M+1-g; designed d_outer >= M-2g+2.");
    puts("NOTE: (n,g) must come from a verified curve/point count; this search does not construct or certify the curve.");
    puts("NOTE: DFR is a conservative bound, not the measured failure rate of the actual decoder.");
    puts("rank  inner alternant(m,n,t)  outer AG(n,k,>=d; M)  log2(DFR upper)");
    shown=0;
    for(size_t j=0;j<search_count && shown<top;++j) {
        Candidate *c=&search_results[j];
        printf("%4u  (%u,%u,%u)                 (%u,%u,>=%u; %u)   %.12g\n",
               shown+1U,c->im,c->in,c->it,c->on,c->ok,c->od,c->om,c->logd);
        ++shown;
    }
    if(search_count==0) puts("No candidates met the target within the requested ranges.");
    else printf("Candidates meeting target: %lu (displayed %u)\n",
                (unsigned long)search_count,shown);
    if(stopped) puts("Search stopped at a safety/result limit; narrow the ranges to obtain a complete list.");
    free(search_results); search_results=NULL; search_count=search_cap=0;
    search_tests=search_cells=0;
    return stopped ? 1 : 0;
}

static int parse_target_log2(const char *s,double *v)
{
    char *e;
    double x;
    if(!strncmp(s,"2^-",3)) {
        errno=0; x=strtod(s+3,&e);
        if(errno || e==s+3 || *e || !(x>=0.0) || !isfinite(x)) return 0;
        *v=-x; return 1;
    }
    errno=0; x=strtod(s,&e);
    if(errno || e==s || *e || !(x>0.0 && x<=1.0) || !isfinite(x)) return 0;
    *v=log(x)/LN2; return 1;
}

static void usage(const char *p)
{
    printf("Usage: %s --outer-n N --outer-k K --outer-d D [inner model]\n",p);
    puts("\nOuter parameters (required): --outer-n N --outer-k K --outer-d D"
         "\n  D is the actual guaranteed minimum distance, not inferred from N,K."
         "\nChoose exactly one inner model:"
         "\n  --p-error P --p-erasure P"
         "\n      iid probabilities that one inner block becomes an error/erasure."
         "\n  --inner-n N --inner-d D --channel-p P"
         "\n      BSC plus inner bounded-distance decoder, radius floor((D-1)/2)."
         "\n  --inner-family golay --golay-type extended|perfect --channel-p P"
         "\n      Golay inner BDD: extended [24,12,8] or perfect [23,12,7]."
         "\n      Optional --inner-shortening S fixes S information coordinates to zero"
         "\n      and deletes them; the guaranteed distance lower bound is retained."
         "\n  Optional --outer-shortening S applies the same shortening rule to"
         "\n      the supplied outer (n,k,d), producing (n-S,k-S,>=d)."
         "\n      All patterns beyond the guaranteed radius count as failures."
         "\n  --inner-n N --inner-weight-file FILE --channel-p P"
         "\n      Binary linear-code weight enumerator; ML pairwise union bound."
         "\n\nParameter search:"
         "\n  BSC mode: --search --target-dfr P --channel-p P"
         "\n  Probability mode: --search --target-dfr P --p-error P [--p-erasure P]"
         "\n  --inner-n-min N --inner-n-max N --inner-d-min D --inner-d-max D"
         "\n  --outer-n-min N --outer-n-max N --outer-k-min K --outer-k-max K"
         "\n  --outer-d-min D --outer-d-max D [--top N]"
         "\n  Family-aware first search (Alternant inner + AG outer):"
         "\n  --inner-family alternant --outer-family ag --target-dfr 2^-128"
         "\n  --channel-p P --inner-m-min M --inner-m-max M"
         "\n  --inner-n-min N --inner-n-max N --inner-t-min T --inner-t-max T"
         "\n  --outer-ag-curve NAME --outer-ag-m M --outer-ag-n N --outer-ag-g G"
         "\n  [--outer-ag-M-min M --outer-ag-M-max M]"
         "\n  AG n and g must be taken from an independently verified curve."
         "\n  P may be written as 1e-20 or 2^-128."
         "\nExamples:"
         "\n  concat_dfr --outer-n 100 --outer-k 80 --outer-d 21"
         "\n    --p-error 1e-5 --p-erasure 2e-6"
         "\n  concat_dfr --outer-n 100 --outer-k 80 --outer-d 21"
         "\n    --inner-n 63 --inner-d 11 --channel-p 0.01"
         "\nOutput includes log2(DFR); this avoids underflow for tiny probabilities."
         "\nSearch tuples are abstract: existence of a code with the requested n,k,d must be verified separately.");
}

int main(int argc,char **argv)
{
    unsigned on=0,ok=0,od=0,in=0,id=0,t,dmin=0;
    unsigned imin=0,imax=0,idmin=0,idmax=0,omin=0,omax=0;
    unsigned okmin=0,okmax=0,odmin=0,odmax=0,top=50;
    unsigned immin=0,immax=0,itmin=0,itmax=0,outer_m=0,ag_n=0,ag_g=0,ag_Mmin=0,ag_Mmax=0;
    int hag_n=0,hag_g=0;
    double pe=-1.0,ps=0.0,pc=-1.0,li=0.0,ld,lpe,lps,target=0.0;
    int hon=0,hok=0,hod=0,hin=0,hid=0,hpc=0,hpe=0,hps=0;
    int search=0,htarget=0,top_set=0;
    const char *weight_file=NULL,*inner_family=NULL,*outer_family=NULL,*ag_curve="user-supplied";
    unsigned inner_shortening=0, outer_shortening=0;
    const char *golay_type=NULL;
    int h_inner_shortening=0, h_outer_shortening=0;
    int i,cm,wm,dm;
    for(i=1;i<argc;++i) {
        if(!strcmp(argv[i],"--help")||!strcmp(argv[i],"-h")) { usage(argv[0]); return 0; }
#define UOPT(name,flag,var) if(!strcmp(argv[i],name)&&i+1<argc){flag=pu(argv[++i],&var);if(!flag)return 2;}
#define POPT(name,flag,var) if(!strcmp(argv[i],name)&&i+1<argc){flag=pp(argv[++i],&var);if(!flag)return 2;}
        UOPT("--outer-n",hon,on)
        else UOPT("--outer-k",hok,ok)
        else UOPT("--outer-d",hod,od)
        else UOPT("--inner-n",hin,in)
        else UOPT("--inner-d",hid,id)
        else POPT("--channel-p",hpc,pc)
        else POPT("--p-error",hpe,pe)
        else POPT("--p-erasure",hps,ps)
        else if(!strcmp(argv[i],"--inner-weight-file")&&i+1<argc) { weight_file=argv[++i]; if(!*weight_file)return 2; }
        else if(!strcmp(argv[i],"--search")) search=1;
        else if(!strcmp(argv[i],"--inner-family")&&i+1<argc) inner_family=argv[++i];
        else if(!strcmp(argv[i],"--outer-family")&&i+1<argc) outer_family=argv[++i];
        else if(!strcmp(argv[i],"--golay-type")&&i+1<argc) golay_type=argv[++i];
        else if(!strcmp(argv[i],"--inner-shortening")&&i+1<argc) {
            h_inner_shortening=pu(argv[++i],&inner_shortening);
            if(!h_inner_shortening)return 2;
        }
        else if(!strcmp(argv[i],"--outer-shortening")&&i+1<argc) {
            h_outer_shortening=pu(argv[++i],&outer_shortening);
            if(!h_outer_shortening)return 2;
        }
        else if(!strcmp(argv[i],"--outer-ag-curve")&&i+1<argc) ag_curve=argv[++i];
        else if(!strcmp(argv[i],"--target-dfr")&&i+1<argc) { htarget=parse_target_log2(argv[++i],&target); if(!htarget)return 2; }
        else if(!strcmp(argv[i],"--target-log2")&&i+1<argc) { char *e; double x; errno=0; x=strtod(argv[++i],&e); if(errno || e==argv[i] || *e || !isfinite(x) || x>0.0)return 2; target=x; htarget=1; }
#define SOPT(name,var) else if(!strcmp(argv[i],name)&&i+1<argc){if(!pu(argv[++i],&var))return 2;}
        SOPT("--inner-n-min",imin)
        SOPT("--inner-m-min",immin)
        SOPT("--inner-m-max",immax)
        SOPT("--inner-t-min",itmin)
        SOPT("--inner-t-max",itmax)
        SOPT("--outer-ag-m",outer_m)
        else if(!strcmp(argv[i],"--outer-ag-n")&&i+1<argc) { hag_n=pu(argv[++i],&ag_n); if(!hag_n)return 2; }
        else if(!strcmp(argv[i],"--outer-ag-g")&&i+1<argc) { hag_g=pu(argv[++i],&ag_g); if(!hag_g)return 2; }
        SOPT("--outer-ag-M-min",ag_Mmin)
        SOPT("--outer-ag-M-max",ag_Mmax)
        SOPT("--inner-n-max",imax)
        SOPT("--inner-d-min",idmin)
        SOPT("--inner-d-max",idmax)
        SOPT("--outer-n-min",omin)
        SOPT("--outer-n-max",omax)
        SOPT("--outer-k-min",okmin)
        SOPT("--outer-k-max",okmax)
        SOPT("--outer-d-min",odmin)
        SOPT("--outer-d-max",odmax)
        else if(!strcmp(argv[i],"--top")&&i+1<argc) { if(!pu(argv[++i],&top))return 2; top_set=1; }
#undef SOPT
        else { fprintf(stderr,"Unknown/incomplete option: %s\n",argv[i]); usage(argv[0]); return 2; }
#undef UOPT
#undef POPT
    }
    /*
     * Family adapter for Golay.  Standard shortening fixes independent
     * information coordinates to zero, then deletes those coordinates.
     * The minimum-distance guarantee is preserved (not increased).
     */
    if(inner_family && strcmp(inner_family,"golay")==0) {
        unsigned base_n, base_k, base_d;
        if(!golay_type || (strcmp(golay_type,"extended")!=0 &&
                           strcmp(golay_type,"perfect")!=0) ||
           !hpc || hin || hid || hpe || hps || weight_file) {
            fputs("Golay mode requires --golay-type extended|perfect and --channel-p; do not combine it with explicit inner-n/d or another inner model.\n",stderr);
            return 2;
        }
        if(strcmp(golay_type,"extended")==0) {
            base_n=24U; base_k=12U; base_d=8U;
        } else {
            base_n=23U; base_k=12U; base_d=7U;
        }
        if(inner_shortening>=base_k) {
            fputs("Golay shortening must be less than k=12.\n",stderr);
            return 2;
        }
        in=base_n-inner_shortening;
        id=base_d;
        hin=hid=1;
        printf("Inner family: %s Golay [%u,%u,%u] shortened by %u -> "
               "n=%u, k=%u, guaranteed d>=%u.\n",
               golay_type,base_n,base_k,base_d,inner_shortening,
               in,base_k-inner_shortening,base_d);
    } else if(golay_type || h_inner_shortening) {
        fputs("--golay-type and --inner-shortening require --inner-family golay.\n",stderr);
        return 2;
    }
    if(h_outer_shortening) {
        if(!hon || !hok || !hod || outer_shortening>=ok) {
            fputs("Outer shortening requires base outer-n/k/d and 0 <= S < outer-k.\n",stderr);
            return 2;
        }
        printf("Outer shortening: (%u,%u,>=%u) by %u -> (%u,%u,>=%u).\n",
               on,ok,od,outer_shortening,on-outer_shortening,
               ok-outer_shortening,od);
        on-=outer_shortening;
        ok-=outer_shortening;
    }

    if(search && inner_family && strcmp(inner_family,"golay")==0) {
        fputs("Golay family mode currently supports direct DFR calculation, not parameter search.\n",stderr);
        return 2;
    }
    if(search) {
        int family_search=(outer_family!=NULL ||
                           (inner_family!=NULL && strcmp(inner_family,"golay")!=0));
        int bsc_search=hpc&&imin&&imax&&idmin&&idmax&&
                       !hpe&&!hps&&!weight_file;
        int prob_search=hpe&&!hpc&&!imin&&!imax&&!idmin&&!idmax&&
                        !weight_file&&pe+ps<=1.0;
        if(family_search) {
            if(!htarget || !inner_family || strcmp(inner_family,"alternant") ||
               !outer_family || strcmp(outer_family,"ag") || !hpc ||
               !immin || !immax || !itmin || !itmax || !outer_m ||
               !hag_n || !hag_g || hpe || hps || weight_file ||
               idmin || idmax || omin || omax ||
               okmin || okmax || odmin || odmax || (top_set && top==0)) {
                fputs("Family search currently requires --inner-family alternant --outer-family ag, --channel-p, inner m/t ranges, and --outer-ag-m/n/g.\n",stderr);
                usage(argv[0]); return 2;
            }
            if(immin>immax || itmin>itmax || immax>12 || outer_m>12 ||
               ag_n>MAX_OUTER_N || pc>0.5) {
                fputs("Invalid alternant/AG family-search ranges. The current AG adapter requires inner m = outer m.\n",stderr); return 2;
            }
            return run_search_alternant_ag(immin,immax,imin,imax,itmin,itmax,
                                            outer_m,ag_n,ag_g,ag_Mmin,ag_Mmax,
                                            pc,target,top_set?top:MAX_SEARCH_RESULTS,
                                            ag_curve);
        }
        if(!htarget||!omin||!omax||!okmin||!okmax||!odmin||!odmax||
           top==0||omin>omax||okmin>okmax||odmin>odmax||
           omax>MAX_OUTER_N||okmax>omax||odmax>omax||
           (hps&&!hpe)||(!bsc_search&&!prob_search)) {
            fputs("Search needs outer ranges, --target-dfr/--target-log2, --top >= 1, and either BSC/inner ranges or --p-error [--p-erasure].\n",stderr); usage(argv[0]); return 2;
        }
        if(bsc_search) {
            if(pc>0.5||imin>imax||idmin>idmax||imax>MAX_INNER_N||idmax>imax) {
                fputs("Invalid BSC inner search ranges or channel probability.\n",stderr); return 2;
            }
            return run_search(imin,imax,idmin,idmax,omin,omax,okmin,okmax,
                              odmin,odmax,pc,target,top);
        }
        return run_search_prob(omin,omax,okmin,okmax,odmin,odmax,
                               pe,ps,target,top);
    }
    if(!hon||!hok||!hod||on==0||on>MAX_OUTER_N||ok==0||ok>on||
       od==0||od>on||od>on-ok+1U||on>MAX_DP_CELLS/od) {
        fputs("Outer parameters invalid, or N*D exceeds the 100-million-step limit. Require 1<=K<=N and 1<=D<=N-K+1.\n",stderr); return 2;
    }
    cm=hin&&hid&&hpc&&!hpe&&!hps&&!weight_file;
    wm=hin&&weight_file&&hpc&&!hid&&!hpe&&!hps;
    dm=hpe&&!hin&&!hid&&!hpc&&!weight_file;
    if((cm+wm+dm)!=1||(hps&&!hpe)) {
        fputs("Choose exactly one complete inner model; use --help.\n",stderr); return 2;
    }
    if(cm) {
        if(in==0||in>MAX_INNER_N||id==0||id>in) { fputs("Invalid inner parameters.\n",stderr); return 2; }
        t=(id-1U)/2U;
        li=binom_tail_log2(in,t,pc);
        pe=li==-HUGE_VAL?0.0:exp(li*LN2); ps=0.0;
        printf("Inner BDD: n=%u, guaranteed d=%u, radius=%u; BSC p=%.12g\n",in,id,t,pc);
        printf("Inner block-failure upper bound: log2(p_error)=%.12g\n",li);
        puts("Model: conservative inner bound; errors beyond the guaranteed radius are counted as failures; strict outer BDD.");
    } else if(wm) {
        if(in==0||in>MAX_INNER_N||pc>0.5) { fputs("Weight-enumerator mode requires inner-n and BSC p <= 0.5.\n",stderr); return 2; }
        li=weight_enum_union_log2(weight_file,in,pc,&dmin);
        if(isnan(li)||dmin==0) { fputs("Could not read a valid weight enumerator file.\n",stderr); return 2; }
        pe=li==-HUGE_VAL?0.0:exp(li*LN2); ps=0.0;
        printf("Inner binary linear code: n=%u, minimum weight=%u; BSC p=%.12g\n",in,dmin,pc);
        printf("Inner ML pairwise union bound: log2(p_error) <= %.12g\n",li);
        puts("Model: binary linear-code weight enumerator and ML union bound; strict outer BDD.");
    } else {
        if(pe+ps>1.0) { fputs("p-error + p-erasure must be <= 1.\n",stderr); return 2; }
        puts("Model: supplied iid inner-decoder error/erasure probabilities; strict outer BDD.");
    }
    lpe=pe==0.0?-HUGE_VAL:log(pe)/LN2;
    lps=ps==0.0?-HUGE_VAL:log(ps)/LN2;
    if(cm||wm) lpe=li;
    ld=outer_log2(on,od,lpe,lps);
    if(isnan(ld)) { fputs("DFR calculation failed (allocation/probability error).\n",stderr); return 1; }
    printf("Outer code: n=%u, k=%u, guaranteed d=%u\n",on,ok,od);
    printf("Outer correction condition: 2*errors + erasures < %u\n",od);
    printf("Inner p_error=%.12g, p_erasure=%.12g\n",pe,ps);
    if(ld==-HUGE_VAL) puts("DFR=0; log2(DFR)=-infinity");
    else {
        printf("log2(DFR)=%.12g\n",ld);
        if(ld>-1020.0) printf("DFR=%.12g\n",exp(ld*LN2));
        else puts("DFR is below the normal double-precision display range.");
    }
    return 0;
}