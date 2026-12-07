#pragma once
#include "common.hpp"
struct V2Options:Options {
    std::string kernel="read",encoding="ascii",aggregate="off",result="compact",probe="linear",scheduler="eager";
    int buffers=0,minimizer=0,buckets=256,chunk=32,poll_us=50;
};
inline V2Options options_v2(int argc,char**argv) {
    V2Options o;std::vector<char*> original{argv[0]};
    for(int i=1;i<argc;i++) {
        std::string a=argv[i];
        if(a=="--help") {std::cout<<"v2: --scheduler legacy|eager --kernel read|warp|supermer|sort --encoding ascii|packed --aggregate off|shared --probe linear|double --result full|compact --buffers N --minimizer M --buckets N --chunk N --poll-us N\n";}
        if(a=="--scheduler"||a=="--kernel"||a=="--encoding"||a=="--aggregate"||a=="--result"||a=="--probe"||a=="--buffers"||a=="--minimizer"||a=="--buckets"||a=="--chunk"||a=="--poll-us") {
            if(i+1==argc)throw std::runtime_error("missing value: "+a);std::string v=argv[++i];
            if(a=="--scheduler")o.scheduler=v;else if(a=="--kernel")o.kernel=v;else if(a=="--encoding")o.encoding=v;else if(a=="--aggregate")o.aggregate=v;else if(a=="--result")o.result=v;else if(a=="--probe")o.probe=v;
            else if(a=="--buffers")o.buffers=std::stoi(v);else if(a=="--minimizer")o.minimizer=std::stoi(v);else if(a=="--buckets")o.buckets=std::stoi(v);else if(a=="--chunk")o.chunk=std::stoi(v);else if(a=="--poll-us")o.poll_us=std::stoi(v);
        } else {original.push_back(argv[i]);if(a!="--help"&&i+1<argc)original.push_back(argv[++i]);}
    }
    static_cast<Options&>(o)=options(int(original.size()),original.data());
    if(!o.buffers)o.buffers=2*o.streams;if(!o.minimizer)o.minimizer=std::min(7,o.k);
    if((o.scheduler!="legacy"&&o.scheduler!="eager")||(o.kernel!="read"&&o.kernel!="warp"&&o.kernel!="supermer"&&o.kernel!="sort")||(o.encoding!="ascii"&&o.encoding!="packed")||(o.aggregate!="off"&&o.aggregate!="shared")||(o.result!="full"&&o.result!="compact")||(o.probe!="linear"&&o.probe!="double")||o.buffers<o.streams||o.buffers>64||o.minimizer<1||o.minimizer>std::min(15,o.k)||o.buckets<4||o.buckets>4096||(o.buckets&(o.buckets-1))||o.chunk<1||o.chunk>4096||o.poll_us<1||o.poll_us>10000)throw std::runtime_error("invalid v2 option");
    if(o.kernel=="sort" && (o.encoding!="ascii"||o.aggregate!="off"||o.batch_bytes>size_t(INT32_MAX)))
        throw std::runtime_error("sort requires --encoding ascii --aggregate off and batch-bytes <= INT32_MAX");
    return o;
}
