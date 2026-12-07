#!/usr/bin/env python3
"""Independent reference; --cpu-only checks layout/sentinel/RLE on CPU,
otherwise verify actual CUB + CUDA result on the user's GPU.
"""
import argparse,collections,json,pathlib,random,subprocess,tempfile
p=argparse.ArgumentParser();p.add_argument('--cpu-only',action='store_true');a=p.parse_args()
r=random.Random(20261205)
cases=[[],[''],['N'*100,'A','AC','NACGTN','acguNN'],['A'*250,'T'*250,'ACGT'*60]*40,
       [''.join(r.choices('ACGTNacgtU',k=r.randrange(0,450))) for _ in range(80)],
       [''.join(r.choices('ACGT',k=400)) for _ in range(80)]]
def reference(reads,k):
    count=collections.Counter();comp=str.maketrans('ACGT','TGCA')
    for seq in reads:
        seq=seq.upper().replace('U','T')
        for start in range(len(seq)-k+1):
            word=seq[start:start+k]
            if any(b not in 'ACGT' for b in word):continue
            word=min(word,word.translate(comp)[::-1]);key=0
            for b in word:key=(key<<2)|'ACGT'.index(b)
            count[key]+=1
    return count
def load(text):return {int(k):int(n) for k,n in (line.split() for line in text.splitlines())}
if a.cpu_only:subprocess.run(['g++','-O2','-std=c++17','-pthread','tests/sort_probe.cpp','-o','tests/sort_probe'],check=True)
checks=0
with tempfile.TemporaryDirectory() as tmp:
    src=pathlib.Path(tmp)/'reads.txt';dump=pathlib.Path(tmp)/'counts.tsv'
    for ci,reads in enumerate(cases):
        src.write_bytes(('\r\n' if ci%2 else '\n').join(reads).encode())
        for k in [1,3,15,31]:
            expected=reference(reads,k)
            if a.cpu_only:
                text=subprocess.check_output(['tests/sort_probe',str(k),str(src)],text=True);assert load(text)==expected;checks+=1
                continue
            for mode,streams,buffers,encoding,kernel in [('pipeline',1,1,'ascii','sort'),('pipeline',2,2,'ascii','sort'),('pipeline',2,4,'ascii','sort'),('serial',2,2,'ascii','sort'),('pipeline',2,2,'ascii','read')]:
                cmd=['./kmer_counting','--input',str(src),'--k',str(k),'--bits','16','--batch-bytes','1024','--batch-reads','3','--threads','4','--mode',mode,'--streams',str(streams),'--buffers',str(buffers),'--kernel',kernel,'--encoding',encoding,'--dump',str(dump)]
                out=json.loads(subprocess.check_output(cmd,text=True,timeout=90));assert load(dump.read_text())==expected,(ci,k,mode,streams,buffers,kernel)
                assert out['valid_kmers']==sum(expected.values()) and out['distinct']==len(expected)
                hist=[0]*255
                for n in expected.values():hist[min(n,255)-1]+=1
                assert out['histogram']==hist
                if kernel=='sort':assert 0<=out['sort_batch_unique_total']<=sum(expected.values())
                checks+=1
            print(f'Validated sort case={ci} k={k}',flush=True)
    if not a.cpu_only:
        src.write_text('\n'.join(cases[-1]))
        for flags in [['--bits','4'],['--bits','16','--batch-bytes','10'],['--bits','16','--encoding','packed'],['--bits','16','--aggregate','shared']]:
            cmd=['./kmer_counting','--input',str(src),'--k','15','--threads','4','--kernel','sort']+flags
            assert subprocess.run(cmd,capture_output=True,timeout=90).returncode!=0;checks+=1
print(f'PASS: {checks} '+('CPU layout/sort/RLE checks; CUB/GPU NOT executed' if a.cpu_only else 'CUDA sort/hash checks, complete counts / histogram / totals'))
