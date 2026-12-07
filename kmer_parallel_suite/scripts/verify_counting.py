#!/usr/bin/env python3
"""Exercise every benchmark strategy against independent Python full counts."""
import collections,json,pathlib,random,subprocess,tempfile
from counting_variants import variants
from verify import reference,load
rng=random.Random(20261207)
cases=[[],[''],['N'*100,'A','acguNN','ACGTNACGT',''],
       ['A'*250,'T'*250,'ACGT'*60]*40,
       [''.join(rng.choices('ACGTNacgtU',k=rng.randrange(0,450))) for _ in range(80)],
       [''.join(rng.choices('ACGT',k=400)) for _ in range(80)]]
checks=0
with tempfile.TemporaryDirectory() as tmp:
    src=pathlib.Path(tmp)/'reads.txt';dump=pathlib.Path(tmp)/'counts.tsv'
    def validate(reads,k,threads=4,streams=2,buffers=4,mode="pipeline"):
        global checks
        expected=reference(reads,k);hist=[0]*255
        for n in expected.values():hist[min(n,255)-1]+=1
        for name,flags in variants():
            dump.unlink(missing_ok=True)
            cmd=['./kmer_counting','--input',str(src),'--k',str(k),'--bits','16','--threads',str(threads),'--mode',mode,'--streams',str(streams),'--buffers',str(buffers),'--scheduler','eager','--encoding','ascii','--result','compact','--batch-bytes','1024','--batch-reads','3','--dump',str(dump),*flags]
            rec=json.loads(subprocess.check_output(cmd,text=True,timeout=90))
            assert load(dump)==expected,(name,k,'key-count')
            assert rec['histogram']==hist,(name,k,'histogram')
            assert rec['valid_kmers']==sum(expected.values()) and rec['distinct']==len(expected),(name,k,'totals')
            checks+=1
    for ci,reads in enumerate(cases):
        sep='\r\n' if ci%2 else '\n';src.write_bytes(sep.join(reads).encode())
        for k in [1,3,15,31]:validate(reads,k)
        print(f'Validated all counting strategies case={ci}',flush=True)
    src.write_text('\n'.join(cases[-1]))
    for k in [1,3,15,31]:validate(cases[-1],k,threads=1,streams=1,buffers=2,mode='serial')
    validate(cases[-1],15,threads=8,streams=1,buffers=1)
    validate(cases[-1],15,threads=8,streams=2,buffers=2)
    validate(cases[-1],15,threads=4,streams=2,buffers=8)
    for name,flags in variants():
        for bound in [['--bits','4'],['--bits','16','--batch-bytes','10']]:
            cmd=['./kmer_counting','--input',str(src),'--k','15','--threads','4',*flags,*bound]
            rec=subprocess.run(cmd,capture_output=True,text=True,timeout=90)
            assert rec.returncode!=0,(name,'expected rejection')
            checks+=1
print(f'PASS: {checks} CUDA counting checks; all 7 methods, full counts / histogram / totals verified')
