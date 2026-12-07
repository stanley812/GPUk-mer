#include "common.hpp"
#include <mutex>
#include <unordered_map>

// atomic/local share the same fixed global table; local changes update frequency.
// sharded uses disjoint fixed-size tables, one mutex for each shard.
struct FixedTable {
    size_t cap,shards,shard_cap;unsigned shard_bits=0;bool locked;
    std::unique_ptr<std::atomic<uint64_t>[]> keys,values;
    std::vector<uint64_t> plain_keys,plain_values;
    std::unique_ptr<std::mutex[]> locks;
    FixedTable(int bits,bool sharded):cap(size_t(1)<<bits),shards(std::min<size_t>(256,cap/16)),shard_cap(cap/shards),locked(sharded) {
        while((size_t(1)<<shard_bits)<shards)++shard_bits;
        if(locked){plain_keys.resize(cap);plain_values.resize(cap);locks.reset(new std::mutex[shards]);}
        else {keys.reset(new std::atomic<uint64_t>[cap]);values.reset(new std::atomic<uint64_t>[cap]);
            for(size_t i=0;i<cap;i++){keys[i].store(0,std::memory_order_relaxed);values[i].store(0,std::memory_order_relaxed);}}
    }
    void add(uint64_t key,uint64_t count=1) {
        uint64_t h=mix64(key),encoded=key+1;
        if(locked) {
            size_t shard=h&(shards-1),offset=shard*shard_cap,pos=(h>>shard_bits)&(shard_cap-1);
            std::lock_guard<std::mutex> guard(locks[shard]);
            for(size_t n=0;n<shard_cap;n++,pos=(pos+1)&(shard_cap-1)) {
                size_t i=offset+pos;
                if(!plain_keys[i]||plain_keys[i]==encoded){plain_keys[i]=encoded;plain_values[i]+=count;return;}
            }
            throw std::runtime_error("hash table full in shard: increase --bits; a shard can fill before the whole table");
        }
        size_t pos=h&(cap-1);
        for(size_t n=0;n<cap;n++,pos=(pos+1)&(cap-1)) {
            uint64_t old=keys[pos].load(std::memory_order_relaxed);
            if(!old)keys[pos].compare_exchange_strong(old,encoded,std::memory_order_relaxed);
            if(!old||old==encoded){values[pos].fetch_add(count,std::memory_order_relaxed);return;}
        }
        throw std::runtime_error("hash table full: increase --bits");
    }
    template<class F> void visit(F fn) const {
        for(size_t i=0;i<cap;i++) {
            uint64_t n=locked?plain_values[i]:values[i].load(std::memory_order_relaxed);
            if(n)fn((locked?plain_keys[i]:keys[i].load(std::memory_order_relaxed))-1,n);
        }
    }
};
int main(int argc,char**argv){try{
    auto start=Clock::now();std::string method="atomic";size_t local_limit=65536;
    std::vector<char*> args{argv[0]};
    for(int i=1;i<argc;i++) {
        std::string flag=argv[i];
        if(flag=="--method"||flag=="--local-keys") {
            if(i+1==argc)throw std::runtime_error("missing value: "+flag);
            std::string val=argv[++i];if(flag=="--method")method=val;else local_limit=std::stoull(val);
        } else {args.push_back(argv[i]);if(flag!="--help"&&i+1<argc)args.push_back(argv[++i]);}
    }
    if((method!="atomic"&&method!="local"&&method!="sharded")||!local_limit||local_limit>10000000)throw std::runtime_error("--method atomic|local|sharded; --local-keys 1..10000000");
    auto o=options(int(args.size()),args.data());Input input(o.input);FixedTable table(o.bits,method=="sharded");
    double setup=elapsed(start);auto count_start=Clock::now();
    std::vector<double> merge_times(o.threads);std::vector<uint64_t> flushes(o.threads),local_max(o.threads);
    parallel(o.threads,[&](int tid){
        if(method!="local") {input.lines(tid,o.threads,[&](const char*s,size_t n){kmers(s,n,o.k,[&](uint64_t key){table.add(key);});});return;}
        std::unordered_map<uint64_t,uint64_t> local;local.reserve(local_limit);
        auto flush=[&]{if(local.empty())return;auto t=Clock::now();for(auto&kv:local)table.add(kv.first,kv.second);local.clear();merge_times[tid]+=elapsed(t);++flushes[tid];};
        input.lines(tid,o.threads,[&](const char*s,size_t n){kmers(s,n,o.k,[&](uint64_t key){
            ++local[key];local_max[tid]=std::max<uint64_t>(local_max[tid],local.size());if(local.size()>=local_limit)flush();
        });});flush();
    });
    double count_s=elapsed(count_start);auto final_start=Clock::now();uint64_t total=0,distinct=0,hist[256]={};Counts counts;
    table.visit([&](uint64_t key,uint64_t n){total+=n;++distinct;++hist[std::min<uint64_t>(n,255)];if(!o.dump.empty())counts.emplace_back(key,n);});
    double final_s=elapsed(final_start),merge_sum=0;uint64_t flush_total=0,max_local=0;
    for(int i=0;i<o.threads;i++){merge_sum+=merge_times[i];flush_total+=flushes[i];max_local=std::max(max_local,local_max[i]);}
    double compute_wall=elapsed(start);std::sort(counts.begin(),counts.end());dump_counts(counts,o.dump);
    std::cout<<"{\"backend\":\"cpu\",\"method\":\""<<method<<"\",\"threads\":"<<o.threads<<",\"k\":"<<o.k<<",\"valid_kmers\":"<<total<<",\"distinct\":"<<distinct<<",\"setup_s\":"<<setup<<",\"count_wall_s\":"<<count_s<<",\"finalize_s\":"<<final_s<<",\"merge_cpu_sum_s\":"<<merge_sum<<",\"local_flushes\":"<<flush_total<<",\"local_max_unique\":"<<max_local<<",\"host_table_bytes\":"<<table.cap*16<<",\"compute_wall_s\":"<<compute_wall<<",\"histogram\":[";
    for(int i=1;i<256;i++){std::cout<<(i>1?",":"")<<hist[i];}
    std::cout<<"]}\n";return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
