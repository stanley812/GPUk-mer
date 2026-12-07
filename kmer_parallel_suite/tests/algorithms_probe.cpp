#include "../src/counting/common.hpp"
#include "../src/counting/algorithms_v2.hpp"
#include <map>
int main(int argc,char**argv) {try {
    if(argc!=6)return 2;int k=std::stoi(argv[1]),m=std::stoi(argv[2]),chunk=std::stoi(argv[3]);std::string mode=argv[4];Input input(argv[5]);
    std::vector<std::string>reads;input.lines(0,1,[&](const char*s,size_t n){reads.emplace_back(s,n);});
    std::string blob;std::vector<size_t> offsets;for(auto&s:reads){offsets.push_back(blob.size());blob+=s;}
    std::vector<uint32_t>packed((blob.size()+15)/16),valid(packed.size());
    for(size_t i=0;i<packed.size();i++)pack16(blob.data()+i*16,std::min<size_t>(16,blob.size()-i*16),packed[i],valid[i]);
    std::map<uint64_t,uint64_t>counts;uint64_t total_starts=0,runs=0;
    for(size_t ri=0;ri<reads.size();ri++) {
        auto&s=reads[ri];
        if(mode=="supermer") {
            supermer_ranges(s.data(),s.size(),k,m,[&](uint32_t start,uint32_t n,uint64_t mini){
                if(start+size_t(n)+k-1>s.size()||!n)throw std::runtime_error("invalid run span");
                for(uint32_t j=0;j<n;j++) {
                    uint64_t f=0,r=0;for(int p=0;p<k;p++){int b=v2_base(s[start+j+p]);if(b>3)throw std::runtime_error("invalid base inside run");f=(f<<2)|b;r|=uint64_t(3-b)<<(2*p);}
                    if(minimizer_of(f,r,k,m)!=mini)throw std::runtime_error("minimizer changed inside run");
                }
                kmers(s.data()+start,size_t(n)+k-1,k,[&](uint64_t key){++counts[key];});total_starts+=n;++runs;
            });
        } else if(mode=="packed") {
            std::string decoded;for(size_t j=0;j<s.size();j++){size_t pos=offsets[ri]+j;int b=(valid[pos/16]>>(pos%16))&1?int((packed[pos/16]>>(2*(pos%16)))&3):4;decoded+="ACGTN"[b];}
            kmers(decoded.data(),decoded.size(),k,[&](uint64_t key){++counts[key];++total_starts;});
        } else if(mode=="warp") {
            if(s.size()>=size_t(k)){size_t starts=s.size()-k+1;
                for(int lane=0;lane<32;lane++)for(size_t start=lane*chunk;start<starts;start+=32*chunk){size_t n=std::min<size_t>(chunk,starts-start);kmers(s.data()+start,n+k-1,k,[&](uint64_t key){++counts[key];++total_starts;});}
            }
        } else return 2;
    }
    for(auto&kv:counts)std::cout<<kv.first<<'\t'<<kv.second<<'\n';
    std::cerr<<"starts="<<total_starts<<" supermers="<<runs<<'\n';return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
