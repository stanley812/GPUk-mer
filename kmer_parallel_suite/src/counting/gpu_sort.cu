#include "options_sort.hpp"
#include <cuda_runtime.h>
#include <condition_variable>
#include <deque>
#include <memory>
#include <mutex>
#define CUDA(call) do { cudaError_t e=(call); if(e!=cudaSuccess) throw std::runtime_error(std::string(#call)+": "+cudaGetErrorString(e)); } while(0)
using U64=unsigned long long;
#include "kernels_v2.cuh"
#include "sort_kernels.cuh"
__device__ uint64_t gpu_mix(uint64_t x) {x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
__device__ int gpu_base(unsigned char c) {switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':case 'U':case 'u':return 3;default:return 4;}}
__device__ void insert_key(U64*keys,U64*values,size_t cap,uint64_t key,int*overflow) {
    size_t pos=gpu_mix(key)&(cap-1); U64 encoded=key+1;
    for(size_t j=0;j<cap;j++,pos=(pos+1)&(cap-1)) {
        U64 old=atomicCAS(keys+pos,0ULL,encoded);
        if(old==0 || old==encoded) {atomicAdd(values+pos,1ULL);return;}
    }
    atomicExch(overflow,1);
}
__global__ void count_reads(const char*seq,const uint32_t*offsets,const uint32_t*lengths,size_t nr,int k,U64*keys,U64*values,size_t cap,int*overflow) {
    size_t tid=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(tid>=nr) return;
    uint64_t f=0,r=0,mask=(1ULL<<(2*k))-1; int valid=0,shift=2*(k-1);
    for(uint32_t j=0;j<lengths[tid];j++) {
        int c=gpu_base((unsigned char)seq[size_t(offsets[tid])+j]);
        if(c==4) {valid=0;f=r=0;continue;}
        f=((f<<2)|c)&mask;r=(r>>2)|(uint64_t(3-c)<<shift);
        if(valid<k) ++valid;
        if(valid>=k) insert_key(keys,values,cap,f<r?f:r,overflow);
    }
}
__global__ void histogram(const U64*values,size_t cap,U64*hist) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i<cap && values[i]) atomicAdd(hist+(values[i]<255?values[i]:255),1ULL);
}
struct Slot {
    char *h=nullptr,*d=nullptr; uint32_t *ho=nullptr,*hl=nullptr,*doo=nullptr,*dl=nullptr;
    size_t bytes=0,reads=0; cudaStream_t stream{}; cudaEvent_t copied{},begin{},end{};
    uint32_t *packed=nullptr,*valid=nullptr,*total=nullptr,*bc=nullptr,*bo=nullptr,*cursor=nullptr;
    SuperRun*runs=nullptr;U64*grouped=nullptr;
    bool sorting=false;int kmer_k=31;size_t potential=0;
    uint32_t *hp=nullptr,*dp=nullptr,*run_counts=nullptr,*n_runs=nullptr;
    U64 *sort_input=nullptr,*sort_output=nullptr,*unique_keys=nullptr;
    void*scratch=nullptr;size_t scratch_bytes=0;
    cudaEvent_t emitted{},sorted{},encoded{};
    explicit Slot(const V2Options&o,cudaStream_t stream_arg):stream(stream_arg) {
        CUDA(cudaMallocHost((void**)&h,o.batch_bytes)); CUDA(cudaMallocHost((void**)&ho,o.batch_reads*4)); CUDA(cudaMallocHost((void**)&hl,o.batch_reads*4));
        CUDA(cudaMalloc((void**)&d,o.batch_bytes)); CUDA(cudaMalloc((void**)&doo,o.batch_reads*4)); CUDA(cudaMalloc((void**)&dl,o.batch_reads*4));
        if(o.encoding=="packed") {size_t words=(o.batch_bytes+15)/16;CUDA(cudaMalloc((void**)&packed,words*4));CUDA(cudaMalloc((void**)&valid,words*4));}
        if(o.kernel=="supermer") {
            CUDA(cudaMalloc((void**)&runs,o.batch_bytes*sizeof(SuperRun)));CUDA(cudaMalloc((void**)&grouped,o.batch_bytes*8));
            CUDA(cudaMalloc((void**)&total,4));CUDA(cudaMalloc((void**)&bc,o.buckets*4));CUDA(cudaMalloc((void**)&bo,(o.buckets+1)*4));CUDA(cudaMalloc((void**)&cursor,o.buckets*4));
        }
        if(o.kernel=="sort") {
            sorting=true;kmer_k=o.k;
            CUDA(cudaMallocHost((void**)&hp,o.batch_reads*4));CUDA(cudaMalloc((void**)&dp,o.batch_reads*4));
            CUDA(cudaMalloc((void**)&sort_input,o.batch_bytes*8));CUDA(cudaMalloc((void**)&sort_output,o.batch_bytes*8));CUDA(cudaMalloc((void**)&unique_keys,o.batch_bytes*8));
            CUDA(cudaMalloc((void**)&run_counts,o.batch_bytes*4));CUDA(cudaMalloc((void**)&n_runs,4));
            size_t sort_bytes=0,rle_bytes=0;
            CUDA(cub::DeviceRadixSort::SortKeys(nullptr,sort_bytes,sort_input,sort_output,int(o.batch_bytes),0,64,stream));
            CUDA(cub::DeviceRunLengthEncode::Encode(nullptr,rle_bytes,sort_output,unique_keys,run_counts,n_runs,int(o.batch_bytes),stream));
            scratch_bytes=std::max(sort_bytes,rle_bytes);CUDA(cudaMalloc(&scratch,scratch_bytes));
            CUDA(cudaEventCreate(&emitted));CUDA(cudaEventCreate(&sorted));CUDA(cudaEventCreate(&encoded));
        }
        CUDA(cudaEventCreate(&copied));CUDA(cudaEventCreate(&begin));CUDA(cudaEventCreate(&end));
    }
    ~Slot() {cudaStreamSynchronize(stream);
        if(sorting){cudaEventDestroy(emitted);cudaEventDestroy(sorted);cudaEventDestroy(encoded);}
        cudaFreeHost(hp);cudaFree(dp);cudaFree(sort_input);cudaFree(sort_output);cudaFree(unique_keys);cudaFree(run_counts);cudaFree(n_runs);cudaFree(scratch);cudaEventDestroy(copied);cudaEventDestroy(begin);cudaEventDestroy(end);cudaFree(packed);cudaFree(valid);cudaFree(total);cudaFree(bc);cudaFree(bo);cudaFree(cursor);cudaFree(runs);cudaFree(grouped);cudaFree(d);cudaFree(doo);cudaFree(dl);cudaFreeHost(h);cudaFreeHost(ho);cudaFreeHost(hl);}
    void append(const char*s,size_t n) {
        if(sorting){hp[reads]=uint32_t(potential);if(n>=size_t(kmer_k))potential+=n-kmer_k+1;}
        ho[reads]=uint32_t(bytes);hl[reads]=uint32_t(n);memcpy(h+bytes,s,n);bytes+=n;++reads;}
};
struct Batch {std::vector<char> seq;std::vector<uint32_t> offsets,lengths;};
struct DeviceTable {
    U64 *keys=nullptr,*values=nullptr,*hist=nullptr;int*overflow=nullptr;size_t cap;
    explicit DeviceTable(int bits):cap(size_t(1)<<bits) {
        CUDA(cudaMalloc((void**)&keys,cap*8));CUDA(cudaMalloc((void**)&values,cap*8));CUDA(cudaMalloc((void**)&hist,258*8));CUDA(cudaMalloc((void**)&overflow,4));
        CUDA(cudaMemset(keys,0,cap*8));CUDA(cudaMemset(values,0,cap*8));CUDA(cudaMemset(hist,0,258*8));CUDA(cudaMemset(overflow,0,4));CUDA(cudaDeviceSynchronize());
    }
    ~DeviceTable(){cudaFree(keys);cudaFree(values);cudaFree(hist);cudaFree(overflow);}
};
struct Streams {
    std::vector<cudaStream_t> handles;
    explicit Streams(int n):handles(n) {for(auto&s:handles)CUDA(cudaStreamCreateWithFlags(&s,cudaStreamNonBlocking));}
    ~Streams() {for(auto&s:handles){cudaStreamSynchronize(s);cudaStreamDestroy(s);}}
};
int main(int argc,char**argv) { try {
    auto start=Clock::now();auto o=options_v2(argc,argv);Input in(o.input);CUDA(cudaFree(nullptr));
    Counts counts;U64 host_hist[256]={};uint64_t valid=0,distinct=0;double kernel_sum_ms=0,h2d_sum_ms=0,prepare_s=0,gpu_init_s=0,final_s=0;U64 supermer_count=0,max_bucket_runs=0;uint64_t batches=0,h2d_bytes=0;U64 sort_unique_total=0;double emit_ms=0,sort_ms=0,rle_ms=0,merge_ms=0;size_t scratch_total_bytes=0;
    {
    DeviceTable table(o.bits);
    Streams streams(o.streams);
    U64 *run_stats=nullptr;CUDA(cudaMalloc((void**)&run_stats,16));CUDA(cudaMemset(run_stats,0,16));
    V2Table tv{table.keys,table.values,table.cap,table.overflow,o.probe=="double"};
    std::vector<std::unique_ptr<Slot>> slots;
    for(int i=0;i<o.buffers;i++) slots.emplace_back(new Slot(o,streams.handles[i%o.streams]));
    U64*sort_stats=nullptr;CUDA(cudaMalloc((void**)&sort_stats,8));CUDA(cudaMemset(sort_stats,0,8));
    for(auto&s:slots)scratch_total_bytes+=s->scratch_bytes;
    CUDA(cudaDeviceSynchronize());
    gpu_init_s=elapsed(start);
    auto submit=[&](Slot&s) {
        ++batches;h2d_bytes+=s.bytes+s.reads*8;
        CUDA(cudaEventRecord(s.begin,s.stream));
        CUDA(cudaMemcpyAsync(s.d,s.h,s.bytes,cudaMemcpyHostToDevice,s.stream));
        CUDA(cudaMemcpyAsync(s.doo,s.ho,s.reads*4,cudaMemcpyHostToDevice,s.stream));
        CUDA(cudaMemcpyAsync(s.dl,s.hl,s.reads*4,cudaMemcpyHostToDevice,s.stream));
        if(s.sorting){CUDA(cudaMemcpyAsync(s.dp,s.hp,s.reads*4,cudaMemcpyHostToDevice,s.stream));h2d_bytes+=s.reads*4;}
        CUDA(cudaEventRecord(s.copied,s.stream));
        int enc=o.encoding=="packed";bool shared=o.aggregate=="shared";
        if(enc && s.bytes) {encode_packed<<<unsigned(((s.bytes+15)/16+255)/256),256,0,s.stream>>>(s.d,uint32_t(s.bytes),s.packed,s.valid);CUDA(cudaGetLastError());}
        if(o.kernel=="sort") {
            int n=int(s.potential);
            if(n) {
                CUDA(cudaMemsetAsync(s.sort_input,0xff,size_t(n)*8,s.stream));
                emit_sort_keys<<<unsigned((s.reads+255)/256),256,0,s.stream>>>(s.d,s.doo,s.dl,s.dp,s.reads,o.k,s.sort_input);CUDA(cudaGetLastError());
            }
            CUDA(cudaEventRecord(s.emitted,s.stream));
            size_t work_bytes=s.scratch_bytes;
            if(n)CUDA(cub::DeviceRadixSort::SortKeys(s.scratch,work_bytes,s.sort_input,s.sort_output,n,0,64,s.stream));
            CUDA(cudaEventRecord(s.sorted,s.stream));
            work_bytes=s.scratch_bytes;
            if(n)CUDA(cub::DeviceRunLengthEncode::Encode(s.scratch,work_bytes,s.sort_output,s.unique_keys,s.run_counts,s.n_runs,n,s.stream));
            CUDA(cudaEventRecord(s.encoded,s.stream));
            if(n)merge_sorted_runs<<<unsigned((s.potential+255)/256),256,0,s.stream>>>(s.unique_keys,s.run_counts,s.n_runs,uint32_t(n),tv,sort_stats);
        } else if(o.kernel=="supermer") {
            CUDA(cudaMemsetAsync(s.total,0,4,s.stream));CUDA(cudaMemsetAsync(s.bc,0,o.buckets*4,s.stream));
            emit_supermers<<<unsigned((s.reads+255)/256),256,0,s.stream>>>(s.d,s.doo,s.dl,s.reads,o.k,o.minimizer,s.runs,s.total,s.bc,o.buckets,uint32_t(o.batch_bytes),table.overflow);CUDA(cudaGetLastError());
            bucket_prefix<<<1,1,0,s.stream>>>(s.bc,s.bo,s.cursor,o.buckets,run_stats);CUDA(cudaGetLastError());
            scatter_supermers<<<unsigned((o.batch_bytes+255)/256),256,0,s.stream>>>(s.runs,s.total,s.bo,s.cursor,s.grouped,uint32_t(o.batch_bytes));CUDA(cudaGetLastError());
            if(shared) count_supermers<true><<<o.buckets,256,0,s.stream>>>(s.d,s.packed,s.valid,enc,s.grouped,s.bc,s.bo,o.k,tv);
            else count_supermers<false><<<o.buckets,256,0,s.stream>>>(s.d,s.packed,s.valid,enc,s.grouped,s.bc,s.bo,o.k,tv);
        } else {
            bool warp=o.kernel=="warp";unsigned blocks=unsigned((s.reads*(warp?32:1)+255)/256);
            if(warp && shared) count_v2<true,true><<<blocks,256,0,s.stream>>>(s.d,s.doo,s.dl,s.reads,o.k,s.packed,s.valid,enc,o.chunk,tv);
            else if(warp) count_v2<false,true><<<blocks,256,0,s.stream>>>(s.d,s.doo,s.dl,s.reads,o.k,s.packed,s.valid,enc,o.chunk,tv);
            else if(shared) count_v2<true,false><<<blocks,256,0,s.stream>>>(s.d,s.doo,s.dl,s.reads,o.k,s.packed,s.valid,enc,o.chunk,tv);
            else count_v2<false,false><<<blocks,256,0,s.stream>>>(s.d,s.doo,s.dl,s.reads,o.k,s.packed,s.valid,enc,o.chunk,tv);
        }
        CUDA(cudaGetLastError());CUDA(cudaEventRecord(s.end,s.stream));
    };
    auto finish=[&](Slot&s) {
        CUDA(cudaEventSynchronize(s.end));float ms=0;CUDA(cudaEventElapsedTime(&ms,s.begin,s.copied));h2d_sum_ms+=ms;
        CUDA(cudaEventElapsedTime(&ms,s.copied,s.end));kernel_sum_ms+=ms;
        if(s.sorting){
            CUDA(cudaEventElapsedTime(&ms,s.copied,s.emitted));emit_ms+=ms;
            CUDA(cudaEventElapsedTime(&ms,s.emitted,s.sorted));sort_ms+=ms;
            CUDA(cudaEventElapsedTime(&ms,s.sorted,s.encoded));rle_ms+=ms;
            CUDA(cudaEventElapsedTime(&ms,s.encoded,s.end));merge_ms+=ms;
        }
        s.bytes=s.reads=s.potential=0;
    };
    if(o.mode=="serial") {
        if(o.threads!=1)throw std::runtime_error("serial uses --threads 1; use pipeline for concurrent CPU readers");
        // Bounded batches, same Slot layout/counting kernel as pipeline.
        // finish() blocks before any next-batch CPU preparation.
        auto&s=*slots[0];auto prep_start=Clock::now();
        auto flush=[&]{if(!s.reads)return;prepare_s+=elapsed(prep_start);submit(s);finish(s);prep_start=Clock::now();};
        in.lines(0,1,[&](const char*read,size_t n){
            if(n>o.batch_bytes)throw std::runtime_error("read larger than --batch-bytes");
            if(s.bytes+n>o.batch_bytes||s.reads==o.batch_reads)flush();
            s.append(read,n);
        });flush();prepare_s+=elapsed(prep_start);
    } else {
        std::mutex mu;std::condition_variable cv;std::deque<int> free_slots,ready,pending;
        bool done=false,cancel=false;std::exception_ptr producer_error;
        for(int i=0;i<o.buffers;i++) free_slots.push_back(i);
        auto prep_start=Clock::now();
        // Supervisor joins POSIX workers; only dispatcher calls CUDA during processing.
        std::thread producers([&]{try {
            parallel(o.threads,[&](int tid){int current=-1;
                auto acquire=[&]{std::unique_lock<std::mutex> lock(mu);cv.wait(lock,[&]{return cancel||!free_slots.empty();});if(cancel) throw std::runtime_error("pipeline cancelled");current=free_slots.front();free_slots.pop_front();};
                auto flush=[&]{if(current>=0){std::lock_guard<std::mutex> lock(mu);ready.push_back(current);current=-1;cv.notify_all();}};
                try {in.lines(tid,o.threads,[&](const char*s,size_t n){
                    if(n>o.batch_bytes) throw std::runtime_error("read larger than --batch-bytes");
                    if(current<0) acquire();
                    if(slots[current]->bytes+n>o.batch_bytes||slots[current]->reads==o.batch_reads) {flush();acquire();}
                    slots[current]->append(s,n);
                });flush();}catch(...){std::lock_guard<std::mutex> lock(mu);cancel=true;cv.notify_all();throw;}
            });
        }catch(...){producer_error=std::current_exception();}
        {std::lock_guard<std::mutex> lock(mu);done=true;cv.notify_all();}});
        try {
            if(o.scheduler=="legacy") {
            for(;;) {
                int id=-1;
                {std::unique_lock<std::mutex> lock(mu);
                 if(ready.empty()&&pending.empty()&&!done&&!cancel) cv.wait(lock,[&]{return done||cancel||!ready.empty();});
                 if(cancel) break;
                 if(!ready.empty()) {id=ready.front();ready.pop_front();}
                 else if(done&&pending.empty()) break;
                }
                if(id>=0) {submit(*slots[id]);pending.push_back(id);}
                if(!pending.empty()) {
                    int oldest=pending.front();cudaError_t status=cudaEventQuery(slots[oldest]->end);
                    if(status!=cudaSuccess&&status!=cudaErrorNotReady) CUDA(status);
                    bool should_wait=false;
                    {std::lock_guard<std::mutex> lock(mu);should_wait=ready.empty();}
                    if(status==cudaSuccess||should_wait) {
                        finish(*slots[oldest]);pending.pop_front();
                        {std::lock_guard<std::mutex> lock(mu);free_slots.push_back(oldest);cv.notify_all();}
                    }
                }
            }
            } else {
            for(;;) {
                // Drain every ready batch before polling: never block on the oldest
                // event immediately after submitting a single batch.
                for(;;) {
                    int id=-1;
                    {std::lock_guard<std::mutex> lock(mu);if(cancel)break;if(!ready.empty()){id=ready.front();ready.pop_front();}}
                    if(id<0)break;submit(*slots[id]);pending.push_back(id);
                }
                for(auto it=pending.begin();it!=pending.end();) {
                    int id=*it;cudaError_t status=cudaEventQuery(slots[id]->end);
                    if(status==cudaSuccess) {finish(*slots[id]);{std::lock_guard<std::mutex> lock(mu);free_slots.push_back(id);cv.notify_all();}it=pending.erase(it);}
                    else {if(status!=cudaErrorNotReady)CUDA(status);++it;}
                }
                std::unique_lock<std::mutex> lock(mu);
                if(cancel)break;
                if(done&&ready.empty()&&pending.empty())break;
                if(ready.empty()) {
                    if(pending.empty())cv.wait(lock,[&]{return cancel||done||!ready.empty();});
                    else cv.wait_for(lock,std::chrono::microseconds(o.poll_us),[&]{return cancel||!ready.empty();});
                }
            }
            }
        }catch(...){ {std::lock_guard<std::mutex> lock(mu);cancel=true;cv.notify_all();}producers.join();throw;}
        producers.join();if(producer_error) std::rethrow_exception(producer_error);
        prepare_s=elapsed(prep_start); // producer + dispatcher span; NOT pure parsing time.
    }
    CUDA(cudaDeviceSynchronize());int overflow=0;CUDA(cudaMemcpy(&overflow,table.overflow,4,cudaMemcpyDeviceToHost));if(overflow) throw std::runtime_error("hash table full: increase --bits; results rejected");
    auto final_start=Clock::now();
    if(o.result=="compact") {
        compact_summary<<<unsigned((table.cap+255)/256),256>>>(table.values,table.cap,table.hist);CUDA(cudaGetLastError());CUDA(cudaDeviceSynchronize());
        U64 summary[258];CUDA(cudaMemcpy(summary,table.hist,sizeof(summary),cudaMemcpyDeviceToHost));
        memcpy(host_hist,summary,sizeof(host_hist));valid=summary[256];distinct=summary[257];
    } else {
        histogram<<<unsigned((table.cap+255)/256),256>>>(table.values,table.cap,table.hist);CUDA(cudaGetLastError());CUDA(cudaDeviceSynchronize());
        CUDA(cudaMemcpy(host_hist,table.hist,sizeof(host_hist),cudaMemcpyDeviceToHost));
    }
    if(o.result=="full"||!o.dump.empty()) {
        std::vector<U64> values(table.cap);CUDA(cudaMemcpy(values.data(),table.values,table.cap*8,cudaMemcpyDeviceToHost));
        std::vector<U64> keys;if(!o.dump.empty()){keys.resize(table.cap);CUDA(cudaMemcpy(keys.data(),table.keys,table.cap*8,cudaMemcpyDeviceToHost));}
        uint64_t host_valid=0,host_distinct=0;
        for(size_t i=0;i<table.cap;i++)if(values[i]){host_valid+=values[i];++host_distinct;if(!o.dump.empty())counts.emplace_back(keys[i]-1,values[i]);}
        if(o.result=="compact"&&(valid!=host_valid||distinct!=host_distinct))throw std::runtime_error("GPU summary mismatch");
        valid=host_valid;distinct=host_distinct;
    }
    CUDA(cudaMemcpy(&supermer_count,run_stats,8,cudaMemcpyDeviceToHost));CUDA(cudaMemcpy(&max_bucket_runs,run_stats+1,8,cudaMemcpyDeviceToHost));CUDA(cudaFree(run_stats));
    CUDA(cudaMemcpy(&sort_unique_total,sort_stats,8,cudaMemcpyDeviceToHost));CUDA(cudaFree(sort_stats));
    final_s=elapsed(final_start);
    } // includes CUDA buffer/table teardown in compute wall time
    double compute_wall=elapsed(start);std::sort(counts.begin(),counts.end());dump_counts(counts,o.dump);
    size_t slot_device_bytes=o.batch_bytes+o.batch_reads*8;
    if(o.encoding=="packed")slot_device_bytes+=((o.batch_bytes+15)/16)*8;
    if(o.kernel=="supermer")slot_device_bytes+=o.batch_bytes*(sizeof(SuperRun)+8)+o.buckets*12+8;
    if(o.kernel=="sort")slot_device_bytes+=o.batch_bytes*28+o.batch_reads*4+4;
    size_t device_provisioned_bytes=(size_t(1)<<o.bits)*16+258*8+4+16+o.buffers*slot_device_bytes+scratch_total_bytes+8;
    std::cout<<"{\"sort_batch_unique_total\":"<<sort_unique_total<<",\"sort_reduction_factor\":"<<(sort_unique_total?double(valid)/sort_unique_total:0)<<",\"emit_sum_ms\":"<<emit_ms<<",\"sort_sum_ms\":"<<sort_ms<<",\"rle_sum_ms\":"<<rle_ms<<",\"merge_sum_ms\":"<<merge_ms<<",\"sort_scratch_bytes\":"<<scratch_total_bytes<<",\"scheduler\":\""<<o.scheduler<<"\",\"device_provisioned_bytes\":"<<device_provisioned_bytes<<",\"batches\":"<<batches<<",\"h2d_bytes\":"<<h2d_bytes<<",\"max_bucket_runs\":"<<max_bucket_runs<<",\"version\":2,\"kernel\":\""<<o.kernel<<"\",\"encoding\":\""<<o.encoding<<"\",\"aggregate\":\""<<o.aggregate<<"\",\"probe\":\""<<o.probe<<"\",\"result\":\""<<o.result<<"\",\"buffers\":"<<o.buffers<<",\"supermers\":"<<supermer_count<<",\"finalize_s\":"<<final_s<<",\"backend\":\"gpu\",\"mode\":\""<<o.mode<<"\",\"threads\":"<<o.threads<<",\"streams\":"<<o.streams<<",\"k\":"<<o.k<<",\"valid_kmers\":"<<valid<<",\"distinct\":"<<distinct<<",\"setup_s\":"<<gpu_init_s<<",\"prepare_or_pipeline_span_s\":"<<prepare_s<<",\"h2d_sum_ms\":"<<h2d_sum_ms<<",\"kernel_sum_ms\":"<<kernel_sum_ms<<",\"compute_wall_s\":"<<compute_wall<<",\"device_table_bytes\":"<<(size_t(1)<<o.bits)*16<<",\"pinned_bytes\":"<<size_t(o.buffers)*(o.batch_bytes+o.batch_reads*(o.kernel=="sort"?12:8))<<",\"histogram\":[";
    for(int i=1;i<256;i++)std::cout<<(i>1?",":"")<<host_hist[i];std::cout<<"]}\n";
    return 0;
} catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;} }
