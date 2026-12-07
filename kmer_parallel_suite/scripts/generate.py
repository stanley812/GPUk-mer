#!/usr/bin/env python3
import argparse,random,pathlib
p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--reads',type=int,default=200000);p.add_argument('--length',type=int,default=150);p.add_argument('--kind',choices=['random','repetitive','variable'],default='repetitive');p.add_argument('--templates',type=int,default=4096);p.add_argument('--seed',type=int,default=42);a=p.parse_args()
r=random.Random(a.seed);templates=[''.join(r.choices('ACGT',k=a.length)) for _ in range(a.templates)]
pathlib.Path(a.out).parent.mkdir(parents=True,exist_ok=True)
with open(a.out,'w') as f:
 for i in range(a.reads):
  s=r.choice(templates) if a.kind=='repetitive' else ''.join(r.choices('ACGT',k=r.randint(35,a.length*2) if a.kind=='variable' else a.length))
  f.write(s+'\n')
print(a.out)
