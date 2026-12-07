#pragma once
#include "algorithms_v2.hpp"
struct V2Table { U64*keys;U64*values;size_t cap;int*overflow;int double_probe; };
__device__ void v2_insert(V2Table t,uint64_t key,U64 delta) {
    uint64_t hash=v2_mix(key);size_t mask=t.cap-1,pos=hash&mask;
    size_t step=t.double_probe?((hash>>32)|1ULL)&mask:1;
    for(size_t j=0;j<t.cap;j++,pos=(pos+step)&mask) {
        U64 old=atomicCAS(t.keys+pos,0ULL,key+1);
        if(old==0 || old==key+1) {atomicAdd(t.values+pos,delta);return;}
    }
    atomicExch(t.overflow,1);
}
__device__ int v2_code(const char*seq,const uint32_t*packed,const uint32_t*valid,size_t i,int encoding) {
    if(!encoding)return v2_base((unsigned char)seq[i]);
    return (valid[i>>4]>>(i&15))&1 ? int((packed[i>>4]>>(2*(i&15)))&3):4;
}
constexpr int LOCAL_SIZE=1024;
template<bool Shared> __device__ void v2_add(V2Table t,uint64_t key,U64*local_keys,U64*local_counts) {
    if constexpr(Shared) {
        size_t pos=v2_mix(key)&(LOCAL_SIZE-1);
        // Bounded search keeps a saturated local table from stalling a block.
        for(int j=0;j<16;j++,pos=(pos+1)&(LOCAL_SIZE-1)) {
            U64 old=atomicCAS(local_keys+pos,0ULL,key+1);
            if(old==0||old==key+1) {atomicAdd(local_counts+pos,1ULL);return;}
        }
    }
    v2_insert(t,key,1);
}
template<bool Shared> __device__ void v2_range(const char*seq,const uint32_t*packed,const uint32_t*valid,
        size_t offset,uint32_t len,int k,int encoding,V2Table t,U64*local_keys,U64*local_counts) {
    uint64_t f=0,r=0,mask=(1ULL<<(2*k))-1;int consecutive=0;
    for(uint32_t j=0;j<len;j++) {
        int c=v2_code(seq,packed,valid,offset+j,encoding);
        if(c==4){consecutive=0;f=r=0;continue;}
        f=((f<<2)|c)&mask;r=(r>>2)|(uint64_t(3-c)<<(2*(k-1)));
        if(consecutive<k)++consecutive;
        if(consecutive>=k)v2_add<Shared>(t,f<r?f:r,local_keys,local_counts);
    }
}
template<bool Shared> __device__ void init_local(U64*keys,U64*counts) {
    if constexpr(Shared) {for(int i=threadIdx.x;i<LOCAL_SIZE;i+=blockDim.x){keys[i]=0;counts[i]=0;}__syncthreads();}
}
template<bool Shared> __device__ void flush_local(V2Table t,U64*keys,U64*counts) {
    if constexpr(Shared) {__syncthreads();for(int i=threadIdx.x;i<LOCAL_SIZE;i+=blockDim.x)if(counts[i])v2_insert(t,keys[i]-1,counts[i]);}
}
__global__ void encode_packed(const char*seq,uint32_t bytes,uint32_t*packed,uint32_t*valid) {
    uint32_t word=blockIdx.x*blockDim.x+threadIdx.x;size_t begin=size_t(word)*16;
    if(begin>=bytes)return;
    uint32_t n=bytes-begin<16?uint32_t(bytes-begin):16;
    pack16(seq+begin,n,packed[word],valid[word]);
}
template<bool Shared,bool Warp> __global__ void count_v2(const char*seq,const uint32_t*offsets,const uint32_t*lengths,
        size_t nr,int k,const uint32_t*packed,const uint32_t*valid,int encoding,int chunk,V2Table table) {
    __shared__ U64 local_keys[LOCAL_SIZE],local_counts[LOCAL_SIZE];init_local<Shared>(local_keys,local_counts);
    size_t tid=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    size_t read=Warp?tid/32:tid;
    if(read<nr) {
        uint32_t len=lengths[read];size_t offset=offsets[read];
        if constexpr(Warp) {
            if(len>=uint32_t(k)) {
                size_t starts=size_t(len)-k+1;
                for(size_t s=(tid&31)*chunk;s<starts;s+=size_t(32)*chunk) {
                    uint32_t take=uint32_t(starts-s<size_t(chunk)?starts-s:chunk);
                    v2_range<Shared>(seq,packed,valid,offset+s,take+k-1,k,encoding,table,local_keys,local_counts);
                }
            }
        } else v2_range<Shared>(seq,packed,valid,offset,len,k,encoding,table,local_keys,local_counts);
    }
    flush_local<Shared>(table,local_keys,local_counts);
}
struct SuperRun {uint32_t offset,starts,bucket;};
struct EmitSuper {
    SuperRun*runs;uint32_t*total;uint32_t*counts;uint32_t offset,buckets,capacity;int*overflow;
    __device__ void operator()(uint32_t start,uint32_t n,uint64_t minimizer) const {
        uint32_t id=atomicAdd(total,1U);if(id>=capacity){atomicExch(overflow,1);return;}
        uint32_t bucket=v2_mix(minimizer)&(buckets-1);
        runs[id]={offset+start,n,bucket};atomicAdd(counts+bucket,1U);
    }
};
__global__ void emit_supermers(const char*seq,const uint32_t*offsets,const uint32_t*lengths,size_t nr,int k,int m,
        SuperRun*runs,uint32_t*total,uint32_t*counts,uint32_t buckets,uint32_t capacity,int*overflow) {
    size_t tid=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(tid<nr)supermer_ranges(seq+offsets[tid],lengths[tid],k,m,EmitSuper{runs,total,counts,offsets[tid],buckets,capacity,overflow});
}
__global__ void bucket_prefix(const uint32_t*counts,uint32_t*offsets,uint32_t*cursor,uint32_t buckets,U64*run_stats) {
    if(blockIdx.x||threadIdx.x)return;
    uint32_t sum=0;for(uint32_t i=0;i<buckets;i++){offsets[i]=sum;sum+=counts[i];cursor[i]=0;atomicMax(run_stats+1,U64(counts[i]));}offsets[buckets]=sum;
    atomicAdd(run_stats,U64(sum));
}
__global__ void scatter_supermers(const SuperRun*runs,const uint32_t*total,const uint32_t*offsets,uint32_t*cursor,
        U64*grouped,uint32_t capacity) {
    uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=*total||i>=capacity)return;
    SuperRun r=runs[i];uint32_t pos=offsets[r.bucket]+atomicAdd(cursor+r.bucket,1U);
    grouped[pos]=(U64(r.starts)<<32)|r.offset;
}
template<bool Shared> __global__ void count_supermers(const char*seq,const uint32_t*packed,const uint32_t*valid,int encoding,
        const U64*grouped,const uint32_t*counts,const uint32_t*offsets,int k,V2Table table) {
    __shared__ U64 local_keys[LOCAL_SIZE],local_counts[LOCAL_SIZE];init_local<Shared>(local_keys,local_counts);
    uint32_t b=blockIdx.x,n=counts[b],off=offsets[b];
    for(uint32_t i=threadIdx.x;i<n;i+=blockDim.x) {
        U64 r=grouped[off+i];uint32_t start=uint32_t(r),starts=uint32_t(r>>32);
        v2_range<Shared>(seq,packed,valid,start,starts+k-1,k,encoding,table,local_keys,local_counts);
    }
    flush_local<Shared>(table,local_keys,local_counts);
}
// Compact end-of-run summary: no full counts D2H unless --dump / --result full.
__global__ void compact_summary(const U64*values,size_t cap,U64*out) {
    __shared__ U64 hist[256],sum[256],distinct[256];
    int lane=threadIdx.x;hist[lane]=0;__syncthreads();
    size_t pos=size_t(blockIdx.x)*blockDim.x+lane;U64 n=pos<cap?values[pos]:0;
    sum[lane]=n;distinct[lane]=n!=0;
    if(n)atomicAdd(hist+(n<255?n:255),1ULL);__syncthreads();
    for(int stride=128;stride;stride>>=1){if(lane<stride){sum[lane]+=sum[lane+stride];distinct[lane]+=distinct[lane+stride];}__syncthreads();}
    if(hist[lane])atomicAdd(out+lane,hist[lane]);
    if(lane==0){atomicAdd(out+256,sum[0]);atomicAdd(out+257,distinct[0]);}
}
