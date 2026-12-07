#pragma once
#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_run_length_encode.cuh>
constexpr U64 INVALID_SORT_KEY=~U64(0);
// Every potential start has a fixed output slot. Invalid windows stay sentinel.
// No global atomic output reservation and no device->host count dependency.
__global__ void emit_sort_keys(const char*seq,const uint32_t*offsets,const uint32_t*lengths,
        const uint32_t*prefix,size_t reads,int k,U64*out) {
    size_t tid=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(tid>=reads)return;
    uint64_t f=0,r=0,mask=(1ULL<<(2*k))-1;int valid=0;
    for(uint32_t j=0;j<lengths[tid];j++) {
        int c=v2_base((unsigned char)seq[size_t(offsets[tid])+j]);
        if(c==4){f=r=0;valid=0;continue;}
        f=((f<<2)|c)&mask;r=(r>>2)|(uint64_t(3-c)<<(2*(k-1)));
        if(valid<k)++valid;
        if(valid>=k)out[size_t(prefix[tid])+j+1-k]=f<r?f:r;
    }
}
__global__ void merge_sorted_runs(const U64*keys,const uint32_t*counts,const uint32_t*num_runs,
        uint32_t max_items,V2Table table,U64*batch_unique_total) {
    uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;uint32_t n=*num_runs;
    if(i==0){uint32_t valid_runs=n;if(n&&keys[n-1]==INVALID_SORT_KEY)--valid_runs;atomicAdd(batch_unique_total,U64(valid_runs));}
    if(i<n && i<max_items && keys[i]!=INVALID_SORT_KEY)v2_insert(table,keys[i],U64(counts[i]));
}
