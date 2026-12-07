#include "../src/counting/common.hpp"
#include "../src/counting/algorithms_v2.hpp"
#include <map>
int main(int argc,char**argv){try{
    if(argc!=3)return 2;int k=std::stoi(argv[1]);Input in(argv[2]);
    std::vector<std::string>reads;in.lines(0,1,[&](const char*s,size_t n){reads.emplace_back(s,n);});
    std::vector<size_t>prefix;size_t potential=0;
    for(auto&s:reads){prefix.push_back(potential);if(s.size()>=size_t(k))potential+=s.size()-k+1;}
    std::vector<uint64_t>keys(potential,UINT64_MAX);
    for(size_t t=0;t<reads.size();t++){
        uint64_t f=0,r=0,mask=(1ULL<<(2*k))-1;int valid=0;
        for(size_t j=0;j<reads[t].size();j++){
            int c=v2_base(reads[t][j]);if(c==4){valid=0;f=r=0;continue;}
            f=((f<<2)|c)&mask;r=(r>>2)|(uint64_t(3-c)<<(2*(k-1)));
            if(valid<k)++valid;if(valid>=k)keys[prefix[t]+j+1-k]=std::min(f,r);
        }
    }
    std::sort(keys.begin(),keys.end());
    for(size_t i=0;i<keys.size();){size_t j=i+1;while(j<keys.size()&&keys[i]==keys[j])++j;if(keys[i]!=UINT64_MAX)std::cout<<keys[i]<<'\t'<<j-i<<'\n';i=j;}
    return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
