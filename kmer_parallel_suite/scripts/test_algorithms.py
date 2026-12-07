#!/usr/bin/env python3
"""CPU executable tests of the exact HD packing / minimizer / ranges helpers.
This is NOT a CUDA concurrency or device-execution test.
"""
import pathlib,random,collections,subprocess,tempfile,itertools
r=random.Random(20261205);checks=0
subprocess.run(['g++','-O2','-std=c++17','-pthread','tests/algorithms_probe.cpp','-o','tests/algorithms_probe'],check=True)
def reference(reads,k):
    out=collections.Counter();comp=str.maketrans('ACGT','TGCA')
    for s in reads:
        s=s.upper().replace('U','T')
        for start in range(len(s)-k+1):
            w=s[start:start+k]
            if any(b not in 'ACGT' for b in w):continue
            w=min(w,w.translate(comp)[::-1]);key=0
            for b in w:key=(key<<2)|'ACGT'.index(b)
            out[key]+=1
    return out
cases=[[],[''],['A'*400,'T'*400,'C'*70,'G'*70,'ACGT'*99,'N','AAAAANAAAAA','acguNN','ACGTNacgt'],
       ['ACGT'*i for i in range(1,40)]]
for _ in range(8):cases.append([''.join(r.choices('ACGTNacgtU?-',weights=[8,8,8,8,1,1,1,1,1,1,1,1],k=r.randrange(0,450))) for _ in range(40)])
with tempfile.TemporaryDirectory() as tmp:
    file=pathlib.Path(tmp)/'reads.txt'
    for ci,reads in enumerate(cases):
        text=('\r\n' if ci%2 else '\n').join(reads)
        if ci%3==0 and reads:text+='\n'
        file.write_bytes(text.encode())
        for k in [1,2,3,7,15,31]:
            expected=reference(reads,k)
            configs=[('packed',min(k,7),32),('warp',min(k,7),1),('warp',min(k,7),7),('warp',min(k,7),32)]
            configs += [('supermer',m,32) for m in sorted({1,min(k,7),min(k,15)})]
            for mode,m,chunk in configs:
                result=subprocess.run(['tests/algorithms_probe',str(k),str(m),str(chunk),mode,str(file)],capture_output=True,text=True,check=True)
                got={int(a):int(b) for a,b in (line.split() for line in result.stdout.splitlines())}
                assert got==expected,(ci,k,m,chunk,mode)
                checks+=1
print(f'PASS: {checks} independent CPU algorithm checks; CUDA execution NOT tested here')
