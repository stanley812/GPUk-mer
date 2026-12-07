#!/usr/bin/env python3
"""Randomized fresh-process wall timing. Full-count comparison precedes timing."""
from counting_variants import variants
import argparse,csv,hashlib,json,os,pathlib,platform,random,statistics,subprocess,tempfile,time

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
    return h.hexdigest()

def parse_baseline_histogram(stdout):
    histogram={}
    for line in stdout.splitlines():
        parts=line.split()
        if len(parts)==2 and all(part.isdigit() for part in parts):
            key,value=map(int,parts)
            if key in histogram:raise RuntimeError('duplicate baseline histogram bin')
            histogram[key]=value
    if set(histogram)!=set(range(1,256)):raise RuntimeError('incomplete baseline histogram')
    return [histogram[i] for i in range(1,256)]

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',required=True);p.add_argument('--out',required=True)
    p.add_argument('--k',type=int,default=31);p.add_argument('--bits',type=int,default=24)
    p.add_argument('--group',choices=['cpu','gpu','hybrid'],required=True)
    p.add_argument('--cpu-threads',nargs='+',type=int,default=[1,2,4,8])
    p.add_argument('--local-keys',type=int,default=65536)
    p.add_argument('--streams',type=int,default=2);p.add_argument('--buffers',type=int,default=4)
    p.add_argument('--batch-bytes',type=int,default=4194304);p.add_argument('--batch-reads',type=int,default=65536);p.add_argument('--repeats',type=int,default=5)
    p.add_argument('--print-commands',action='store_true',help='print configuration JSON without executing or creating results')
    a=p.parse_args()
    if a.repeats<5:p.error('at least 5 repeats required')
    if not 1<=a.k<=31 or not 4<=a.bits<=30:p.error('k=1..31; bits=4..30')
    if a.buffers<a.streams:p.error('buffers must be >= streams')
    if any(n<1 or n>256 for n in a.cpu_threads) or len(set(a.cpu_threads))!=len(a.cpu_threads) or 1 not in a.cpu_threads:p.error('unique CPU threads 1..256 including 1 required')
    common=['--input',a.input,'--k',str(a.k),'--bits',str(a.bits)]
    def gpu_cmd(threads,streams,buffers,mode,flags):
        return ['./kmer_counting',*common,'--threads',str(threads),'--streams',str(streams),'--buffers',str(buffers),'--mode',mode,'--batch-bytes',str(a.batch_bytes),'--batch-reads',str(a.batch_reads),'--scheduler','eager','--result','compact','--encoding','ascii',*flags]
    if a.group=='cpu':
        configs=[('fixed_original_cpu',['./baseline_fixed/kc-c1-fast',str(a.k),str(a.bits),a.input])]
        for method in ['atomic','local','sharded']:
            for nt in a.cpu_threads:
                configs.append((f'{method}_t{nt}',['./kmer_cpu',*common,'--threads',str(nt),'--method',method,'--local-keys',str(a.local_keys)]))
        control='atomic_t1';baseline='fixed_original_cpu'
    elif a.group=='gpu':
        configs=[('fixed_original_cuda',['./baseline_fixed/cuda-fast',str(a.k),str(a.bits),a.input])]
        for name,flags in variants():configs.append((name,gpu_cmd(1,a.streams,a.buffers,'serial',flags)))
        control='direct';baseline='fixed_original_cuda'
    else:
        flags=variants()[0][1]
        configs=[('fixed_original_cuda',['./baseline_fixed/cuda-fast',str(a.k),str(a.bits),a.input]),('no_overlap_t1_s1_b2',gpu_cmd(1,1,2,'serial',flags))]
        specs=[(1,1,2),(2,1,2),(4,1,2),(4,2,2),(4,2,4),(4,2,8)]
        for nt,streams,buffers in specs:configs.append((f'pipeline_t{nt}_s{streams}_b{buffers}',gpu_cmd(nt,streams,buffers,'pipeline',flags)))
        control='no_overlap_t1_s1_b2';baseline='fixed_original_cuda'
    if a.print_commands:
        print(json.dumps(configs,indent=2));return
    out=pathlib.Path(a.out)
    if out.exists():p.error('choose a new --out directory; existing results are preserved')
    out.mkdir(parents=True)
    # Preflight is outside timing. CPU/GPU complete key-count dumps must agree.
    expected=None;preflight={}
    with tempfile.TemporaryDirectory() as tmp:
        dump=pathlib.Path(tmp)/'counts.tsv';ordered=pathlib.Path(tmp)/'sorted.tsv'
        for name,cmd in configs:
            env=dict(os.environ);env.pop('DUMP_COUNTS',None)
            dump.unlink(missing_ok=True)
            if name.startswith('fixed_original_'):env['DUMP_COUNTS']=str(dump);verify_cmd=cmd
            else:verify_cmd=[*cmd,'--dump',str(dump)]
            r=subprocess.run(verify_cmd,env=env,capture_output=True,text=True,timeout=1800)
            if r.returncode:raise RuntimeError(name+': '+r.stderr)
            with open(ordered,'wb') as f:subprocess.run(['sort','-n',str(dump)],env=dict(os.environ,LC_ALL='C'),stdout=f,check=True)
            total=distinct=0
            with open(ordered) as full_counts:
                for line in full_counts:
                    key,count=map(int,line.split());total+=count;distinct+=1
            preflight[name]=dict(valid_kmers=total,distinct=distinct)
            digest=sha(ordered)
            if expected is None:expected=digest
            if digest!=expected:raise RuntimeError('full key-count mismatch: '+name)
            print('Verified full key-count:',name,flush=True)
    def run(name,cmd):
        env=dict(os.environ);env.pop('DUMP_COUNTS',None)
        begin=time.perf_counter();r=subprocess.run(cmd,env=env,text=True,capture_output=True,timeout=1800);wall=time.perf_counter()-begin
        if r.returncode:raise RuntimeError(name+': '+r.stderr)
        if name.startswith('fixed_original_'):
            result=dict(histogram=parse_baseline_histogram(r.stdout),**preflight[name],totals_source='preflight_full_dump')
        else:result=json.loads(r.stdout)
        result.update(config=name,process_wall_s=wall,command=cmd)
        return result
    expected_hist=None
    for name,cmd in configs:
        rec=run(name,cmd)
        if expected_hist is None:expected_hist=rec['histogram']
        if rec['histogram']!=expected_hist:raise RuntimeError('warmup histogram mismatch: '+name)
    rows=[];rng=random.Random(20261207)
    with open(out/'runs.jsonl','w') as log:
        for trial in range(a.repeats):
            order=configs.copy();rng.shuffle(order)
            for name,cmd in order:
                rec=run(name,cmd)
                if rec['histogram']!=expected_hist:raise RuntimeError('histogram mismatch: '+name)
                rec['trial']=trial+1;rows.append(rec);log.write(json.dumps(rec)+'\n');log.flush()
            print(f'finished trial {trial+1}/{a.repeats}',flush=True)
    summary=[]
    for name,_ in configs:
        rr=[r for r in rows if r['config']==name];times=[r['process_wall_s'] for r in rr];median=statistics.median(times)
        record=dict(config=name,median_s=median,stdev_s=statistics.stdev(times),min_s=min(times),max_s=max(times),repeats=len(times),valid_Mkmers_s=rr[0]['valid_kmers']/median/1e6)
        for metric in ['setup_s','count_wall_s','prepare_or_pipeline_span_s','h2d_sum_ms','kernel_sum_ms','finalize_s','emit_sum_ms','sort_sum_ms','rle_sum_ms','merge_sum_ms','sort_reduction_factor','device_provisioned_bytes','merge_cpu_sum_s','local_flushes','local_max_unique','supermers','batches','valid_kmers','distinct']:
            if metric in rr[0]:record[metric+'_median']=statistics.median(r[metric] for r in rr)
        summary.append(record)
    byname={r['config']:r for r in summary}
    for r in summary:
        r['speedup_vs_baseline']=byname[baseline]['median_s']/r['median_s']
        r['speedup_vs_control']=byname[control]['median_s']/r['median_s']
        r['baseline']=baseline;r['control']=control
        if a.group=='cpu' and not r['config'].startswith('fixed_'):
            method=r['config'].rsplit('_t',1)[0]
            r['speedup_vs_method_t1']=byname[method+'_t1']['median_s']/r['median_s']
    fields=list(dict.fromkeys(k for row in summary for k in row))
    with open(out/'summary.csv','w') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(summary)
    metadata=dict(args=vars(a),baseline=baseline,control=control,hostname=platform.node(),platform=platform.platform(),input_sha256=sha(a.input),counts_sha256=expected,timing='fresh-process wall including setup, input, strategy, summary and cleanup; warm page cache; randomized 5+ repeats; correctness dumps outside timing',group_notes={'cpu':'three CPU counting algorithms; local extra memory/merges counted; shards can fill before total capacity','gpu':'CPU single-reader bounded preparation and GPU counting never overlap; same scheduling and buffers for all GPU counting methods','hybrid':'fixed direct counting; isolate overlap, readers, streams, then buffers; each row command records exact settings'}[a.group])
    for cmd in [['g++','--version'],['nvcc','--version'],['nvidia-smi']]:
        try:metadata[' '.join(cmd)]=subprocess.run(cmd,capture_output=True,text=True).stdout
        except FileNotFoundError:pass
    metadata['source_sha256']={str(p):sha(p) for folder in ['src','baseline_fixed'] for p in pathlib.Path(folder).rglob('*') if p.is_file() and p.suffix in {'.cpp','.cu','.cuh','.hpp','.c','.txt'}}
    (out/'environment.json').write_text(json.dumps(metadata,indent=2))
    for r in summary:
        print(f"{r['config']:28s} {r['median_s']:.6f} s  {r['speedup_vs_baseline']:.3f}x vs {baseline}  {r['speedup_vs_control']:.3f}x vs {control}")
    print('Saved:',out/'summary.csv')
if __name__=='__main__':main()
