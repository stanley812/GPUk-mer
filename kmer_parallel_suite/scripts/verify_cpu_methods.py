#!/usr/bin/env python3
"""Independent substring/reverse-complement oracle; --gpu exercises both CUDA programs."""
import argparse,collections,json,pathlib,random,subprocess,tempfile

def reference(reads,k):
    counts=collections.Counter();comp=str.maketrans('ACGT','TGCA')
    for seq in reads:
        seq=seq.upper().replace('U','T')
        for i in range(len(seq)-k+1):
            word=seq[i:i+k]
            if set(word)<=set('ACGT'):
                word=min(word,word.translate(comp)[::-1]);key=0
                for b in word:key=key*4+'ACGT'.index(b)
                counts[key]+=1
    return dict(counts)

def load(path):
    pairs=[tuple(map(int,line.split())) for line in path.read_text().splitlines()]
    assert len(dict(pairs))==len(pairs),'duplicate dumped keys'
    return dict(pairs)

def main():
    p=argparse.ArgumentParser();p.add_argument('--gpu',action='store_true');a=p.parse_args()
    rng=random.Random(47)
    cases=[([],False,False),([''],False,False),
      (['A','TTTTTT','acgu','N','','ACGTNACGT','A'*270,'G'*40],False,False),
      ([''.join(rng.choices('ACGTNacgtU',k=rng.randrange(0,280))) for _ in range(137)],True,False),
      (['A'*270,'T'*270,'ACGT'*50]*40,False,True),
      ([''.join(rng.choices('ACGT',k=5000)),'NNN','ACGT'*3],False,True)]
    checks=0
    configs=[('./kmer_cpu',n,['--method',method,'--local-keys','7']) for method in ['atomic','local','sharded'] for n in [1,2,4,8]]
    if a.gpu:
        configs += [('./kmer_gpu',1,['--streams','2','--buffers','4'])]
        configs += [('./kmer_pipeline',n,['--streams',str(st),'--buffers',str(b)]) for n,st,b in [(1,1,2),(4,2,4),(8,2,2),(4,2,6)]]
    with tempfile.TemporaryDirectory() as tmp:
        src=pathlib.Path(tmp)/'reads.txt';dump=pathlib.Path(tmp)/'counts.tsv'
        for ci,(reads,crlf,no_final) in enumerate(cases):
            sep='\r\n' if crlf else '\n'
            src.write_bytes((sep.join(reads)+('' if no_final or not reads else sep)).encode())
            for k in [1,3,15,31]:
                expected=reference(reads,k);hist=[0]*255
                for n in expected.values():hist[min(n,255)-1]+=1
                for exe,nt,extra in configs:
                    cmd=[exe,'--input',str(src),'--k',str(k),'--threads',str(nt),'--bits','15','--dump',str(dump),'--batch-bytes','8192' if ci==5 else '300','--batch-reads','3',*extra]
                    result=json.loads(subprocess.check_output(cmd,text=True,timeout=90))
                    assert load(dump)==expected,(ci,k,exe,nt,'key-count')
                    assert result['valid_kmers']==sum(expected.values()),(ci,k,exe,'total')
                    assert result['distinct']==len(expected),(ci,k,exe,'distinct')
                    assert result['histogram']==hist,(ci,k,exe,'histogram')
                    checks+=1
        src.write_text('\n'.join(''.join(rng.choices('ACGT',k=100)) for _ in range(80)))
        exes=['./kmer_cpu']+(['./kmer_gpu','./kmer_pipeline'] if a.gpu else [])
        for exe in exes:
            cmd=[exe,'--input',str(src),'--k','15','--bits','4']
            r=subprocess.run(cmd,capture_output=True,text=True,timeout=90)
            assert r.returncode and 'hash table full' in r.stderr,(exe,'overflow rejection',r.stderr)
            checks+=1
        for method in ['local','sharded']:
            r=subprocess.run(['./kmer_cpu','--input',str(src),'--k','15','--bits','4','--threads','4','--method',method,'--local-keys','7'],capture_output=True,text=True,timeout=90)
            assert r.returncode and 'hash table full' in r.stderr,(method,'overflow rejection')
            checks+=1
        for text in ['@read\nACGT\n+\nIIII\n','>read\nACGT\n']:
            src.write_text(text)
            for exe in exes:
                r=subprocess.run([exe,'--input',str(src)],capture_output=True,text=True,timeout=90)
                assert r.returncode and 'one read per line' in r.stderr,(exe,'format rejection',r.stderr)
                checks+=1
        if a.gpu:
            src.write_text('A'*301+'\n')
            for exe in exes[1:]:
                r=subprocess.run([exe,'--input',str(src),'--batch-bytes','300','--bits','14'],capture_output=True,text=True,timeout=90)
                assert r.returncode and 'read larger' in r.stderr,(exe,'batch bound',r.stderr)
                checks+=1
    print(f'PASS: {checks} independent full key-count / histogram / totals and error checks; '+('CPU + both GPU programs' if a.gpu else 'CPU only; CUDA execution NOT tested'))
if __name__=='__main__':main()
