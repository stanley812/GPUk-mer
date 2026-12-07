#pragma once
#include <cstdint>
#ifdef __CUDACC__
#define KM_HD __host__ __device__
#else
#define KM_HD
#endif
KM_HD inline int v2_base(unsigned char c) {
    switch(c) {case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':case 'U':case 'u':return 3;default:return 4;}
}
KM_HD inline uint64_t v2_mix(uint64_t x) { x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31); }
// Minimum m-mer across BOTH orientations. Identical canonical k-mers always
// have the same minimizer, independent of the direction of the source read.
KM_HD inline uint64_t minimizer_of(uint64_t f,uint64_t r,int k,int m) {
    uint64_t mask=(1ULL<<(2*m))-1,best=mask;
    for(int j=0;j<=k-m;j++) {uint64_t a=f&mask,b=r&mask;if(a<best)best=a;if(b<best)best=b;f>>=2;r>>=2;}
    return best;
}
// Consecutive VALID starts with the same minimizer are one super-k-mer.
// emit(start, number_of_starts, minimizer). Its sequence spans k+starts-1 bases.
template<class Emit> KM_HD void supermer_ranges(const char*seq,uint32_t n,int k,int m,Emit emit) {
    uint64_t f=0,r=0,mask=(1ULL<<(2*k))-1,previous=0;
    uint32_t run_start=0,run_count=0;int valid=0;
    for(uint32_t i=0;i<n;i++) {
        int c=v2_base((unsigned char)seq[i]);
        if(c==4) {if(run_count)emit(run_start,run_count,previous);run_count=0;valid=0;f=r=0;continue;}
        f=((f<<2)|c)&mask;r=(r>>2)|(uint64_t(3-c)<<(2*(k-1)));
        if(valid<k)++valid;
        if(valid>=k) {
            uint64_t mini=minimizer_of(f,r,k,m);uint32_t start=i+1-k;
            if(run_count && mini==previous && start==run_start+run_count)++run_count;
            else {if(run_count)emit(run_start,run_count,previous);run_start=start;run_count=1;previous=mini;}
        }
    }
    if(run_count)emit(run_start,run_count,previous);
}
// Pack 16 bases per 32-bit word plus a 16-bit validity mask in a uint32_t.
// Invalid bases retain a separate bit, so N is never silently converted to A.
KM_HD inline void pack16(const char*s,uint32_t n,uint32_t&word,uint32_t&valid) {
    word=valid=0;
    for(uint32_t i=0;i<n;i++) {int c=v2_base((unsigned char)s[i]);if(c<4){word|=uint32_t(c)<<(2*i);valid|=1U<<i;}}
}
