#!/usr/bin/env python3
"""Verify unchanged fixed baselines on their supported nonempty equal-length input."""
import argparse,json,os,pathlib,random,subprocess,tempfile
from verify import reference,load
from benchmark_suite import parse_baseline_histogram
p=argparse.ArgumentParser();p.add_argument('--gpu',action='store_true');a=p.parse_args()
rng=random.Random(20261207)
cases=[['A'*150,'T'*150,'C'*150,'G'*150,'ACGT'*37+'AC']*10,
       [''.join(rng.choices('ACGTNacgtU',k=150)) for _ in range(80)]]
checks=0
with tempfile.TemporaryDirectory() as tmp:
    src=pathlib.Path(tmp)/'reads.txt';dump=pathlib.Path(tmp)/'counts.tsv'
    for reads in cases:
        src.write_text('\n'.join(reads)+'\n')
        for k in [1,3,15,31]:
            expected=reference(reads,k);hist=[0]*255
            for n in expected.values():hist[min(n,255)-1]+=1
            binaries=['./baseline_fixed/kc-c1-fast']+(['./baseline_fixed/cuda-fast'] if a.gpu else [])
            for exe in binaries:
                env=dict(os.environ,DUMP_COUNTS=str(dump));dump.unlink(missing_ok=True)
                r=subprocess.run([exe,str(k),'14',str(src)],env=env,capture_output=True,text=True,timeout=90)
                if r.returncode:raise RuntimeError(exe+': '+r.stderr)
                assert load(dump)==expected,(exe,k,'full key-count')
                assert parse_baseline_histogram(r.stdout)==hist,(exe,k,'histogram')
                checks+=1
print(f'PASS: {checks} fixed-baseline full-count/histogram checks; '+('CPU and CUDA' if a.gpu else 'CPU only; CUDA NOT executed'))
