#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include <pthread.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
using Clock = std::chrono::steady_clock;
inline double elapsed(Clock::time_point start) { return std::chrono::duration<double>(Clock::now()-start).count(); }
struct Options {
    std::string input, dump, mode="pipeline";
    int k=31, threads=1, bits=22, streams=2, buffers=4;
    size_t batch_bytes=4*1024*1024, batch_reads=65536;
};
inline Options options(int argc,char**argv) {
    Options o;
    for(int i=1;i<argc;i++) {
        std::string a=argv[i];
        if(a=="--help") { std::cout<<"--input reads.txt --k 31 --threads N --bits 22 [--dump counts.tsv] [GPU: --streams 2 --buffers 4 --batch-bytes 4194304 --batch-reads 65536]\n"; std::exit(0); }
        if(i+1==argc) throw std::runtime_error("missing value: "+a);
        std::string v=argv[++i];
        if(a=="--input") o.input=v; else if(a=="--dump") o.dump=v;
        else if(a=="--k") o.k=std::stoi(v); else if(a=="--threads") o.threads=std::stoi(v);
        else if(a=="--buffers") o.buffers=std::stoi(v);
        else if(a=="--bits") o.bits=std::stoi(v); else if(a=="--streams") o.streams=std::stoi(v);
        else if(a=="--batch-bytes") o.batch_bytes=std::stoull(v); else if(a=="--batch-reads") o.batch_reads=std::stoull(v);
        else throw std::runtime_error("unknown argument: "+a);
    }
    if(o.input.empty()||o.k<1||o.k>31||o.bits<4||o.bits>30||o.threads<1||o.threads>256||o.streams<1||o.streams>32||o.buffers<o.streams||o.buffers>64||o.batch_bytes<1||o.batch_bytes>UINT32_MAX||o.batch_reads<1||o.batch_reads>UINT32_MAX) throw std::runtime_error("invalid arguments; k=1..31, bits=4..30; positive batch capacities; buffers >= streams");
    return o;
}
struct Input {
    int fd=-1; const char* data=nullptr; size_t size=0;
    explicit Input(const std::string& path) {
        fd=open(path.c_str(),O_RDONLY); if(fd<0) throw std::runtime_error("cannot open input");
        struct stat st{}; if(fstat(fd,&st)) { close(fd); throw std::runtime_error("fstat failed"); }
        size=st.st_size;
        if(size) { void*p=mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,0); if(p==MAP_FAILED) { close(fd); throw std::runtime_error("mmap failed"); } data=(const char*)p; }
    }
    ~Input() { if(data) munmap((void*)data,size); if(fd>=0) close(fd); }
    template<class F> void lines(int tid,int nt,F fn) const {
        size_t begin=size*size_t(tid)/nt, end=size*size_t(tid+1)/nt;
        if(begin && data[begin-1]!='\n') while(begin<size && data[begin-1]!='\n') ++begin;
        while(begin<end) {
            size_t stop=begin; while(stop<size && data[stop]!='\n') ++stop;
            size_t len=stop-begin; if(len && data[begin+len-1]=='\r') --len;
            if(len && (data[begin]=='>' || data[begin]=='@' || data[begin]=='+')) throw std::runtime_error("expected one read per line; convert FASTA/FASTQ first");
            fn(data+begin,len); begin=stop+1;
        }
    }
};
inline uint64_t mix64(uint64_t x) { x^=x>>30; x*=0xbf58476d1ce4e5b9ULL; x^=x>>27; x*=0x94d049bb133111ebULL; return x^(x>>31); }
inline int base(unsigned char c) { switch(c) { case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':case 'U':case 'u':return 3;default:return 4; } }
template<class F> void kmers(const char*s,size_t n,int k,F fn) {
    uint64_t f=0,r=0,mask=(1ULL<<(2*k))-1; int valid=0,shift=2*(k-1);
    for(size_t i=0;i<n;i++) { int c=base((unsigned char)s[i]); if(c==4) {f=r=0;valid=0;continue;} f=((f<<2)|c)&mask; r=(r>>2)|(uint64_t(3-c)<<shift); if(valid<k) ++valid; if(valid>=k) fn(std::min(f,r)); }
}
using Counts=std::vector<std::pair<uint64_t,uint64_t>>;
inline void dump_counts(const Counts& counts,const std::string&path) {
    if(path.empty()) return;
    std::ofstream out(path); if(!out) throw std::runtime_error("cannot write dump");
    for(auto &kv:counts) out<<kv.first<<'\t'<<kv.second<<'\n';
    if(!out) throw std::runtime_error("dump write failed");
}
// Throwing code never escapes a Pthreads entry point.
struct Job { std::function<void()> fn; std::exception_ptr error; };
inline void* enter_job(void*p) { auto&j=*(Job*)p; try {j.fn();} catch(...) {j.error=std::current_exception();} return nullptr; }
inline void parallel(int nt,const std::function<void(int)>& fn) {
    if(nt==1) {fn(0);return;}
    std::vector<Job> jobs(nt); std::vector<pthread_t> threads(nt); int started=0;
    for(int i=0;i<nt;i++) { jobs[i].fn=[&,i]{fn(i);}; if(pthread_create(&threads[i],nullptr,enter_job,&jobs[i])) break; ++started; }
    for(int i=0;i<started;i++) pthread_join(threads[i],nullptr);
    if(started!=nt) throw std::runtime_error("pthread_create failed");
    for(auto&j:jobs) if(j.error) std::rethrow_exception(j.error);
}
