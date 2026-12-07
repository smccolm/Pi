"""Standalone Chudnovsky experiment. All output stays beside this script."""
import argparse
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import statistics
import time

import kernel
from flint import ctx
import cutoff
import ten_kernels
from ten_verify import encode,decode,score

HERE=Path(__file__).resolve().parent
RECORDED=HERE.parent/'ten_second_results'/'PI-HYP-018.json'
IDENT='PI-HYP-018'


def save(path,value):
    partial=path.with_suffix('.tmp')
    partial.write_text(json.dumps(value,indent=2),encoding='utf8')
    partial.replace(path)


def profile(args,out):
    data=[]
    for cancel in args.cancel:
        for workers in args.workers:
            start=time.perf_counter()
            p=kernel.Prefix(workers,cancel)
            try:
                for n in args.schedule:
                    tick=time.perf_counter()
                    p.extend(n)
                    mid=time.perf_counter()
                    value,_,_,_=p.value()
                    end=time.perf_counter()
                    # Include packet construction when estimating the cost of a checkpoint.
                    raw=encode(value)
                    done=time.perf_counter()
                    data.append(dict(workers=workers,cancel=cancel,n=n,bytes=len(raw),tree=mid-tick,
                                     finalization=end-mid,packet=done-end,elapsed=done-start))
                    print(data[-1],flush=True)
            finally:
                p.close()
            del value,raw
    save(out,data)


def run(args,out):
    out.mkdir(parents=True,exist_ok=True)
    certs=out/'certificates'
    certs.mkdir(exist_ok=True)
    def retain(value,requested):
        raw=encode(value)
        key=hashlib.sha256(raw).hexdigest()
        dest=certs/(key+'.bin')
        if not dest.exists():
            dest.write_bytes(raw)
        return dict(certificate_sha256=key)
    baseline=json.loads(RECORDED.read_bytes())
    candidate=dict(backend='native',workers=args.workers[0],cancel=args.cancel[0],schedule=args.schedule,
                   stride=args.stride,implementation='C Chudnovsky binary splitting with retained prefix')
    env=json.loads((RECORDED.parent/'environment.json').read_bytes())
    configuration=dict(candidate=candidate,baseline=baseline['selected'],budget_ns=10_000_000_000,
        repeats=args.repeats,paired=args.paired,cpu=env['cpu'],platform=env['platform'],flint=env['flint'],
        sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
            [HERE/'chudnovsky.c',HERE/'chudnovsky.dll',HERE/'kernel.py',HERE/'experiment.py',HERE.parent/'cutoff.py']})
    config=out/'configuration.json'
    if config.exists() and json.loads(config.read_bytes())!=configuration:
        raise ValueError('Use a fresh output folder for changed settings.')
    save(config,configuration)
    for repetition in range(1,args.repeats+1):
        names=['baseline','candidate'] if args.paired else ['candidate']
        if repetition%2==0:
            names.reverse()
        for name in names:
            dest=out/f'{repetition:02d}-{name}.json'
            if dest.exists():
                continue
            orig=name=='baseline'
            plan=baseline['selected'] if orig else candidate
            fn=ten_kernels.checkpoints if orig else kernel.checkpoints
            mode=baseline['strategy'] if orig else 'incremental'
            stamp=datetime.now(timezone.utc).isoformat()
            trial=cutoff.timed(IDENT,plan,mode,configuration['budget_ns'],checkpoint_fn=fn,verifier=retain)
            assert trial['observed_exit_code']==-15
            assert trial['deadline_qpc_ns']-trial['window_start_qpc_ns']==configuration['budget_ns']
            assert all(c['received_ns']<=configuration['budget_ns'] for c in trial['checkpoints'])
            save(dest,dict(trial,started_utc=stamp))
            print(repetition,name,'terms',trial.get('steps'), 'last ms',round(trial.get('last_report_ns',0)/1e6),flush=True)
    verify(out)


def verify(out):
    paths=sorted(out.glob('[0-9][0-9]-*.json'))
    runs=[json.loads(p.read_bytes()) for p in paths]
    # One certified reference bucket for all trials; compute it outside all timed windows.
    precision=max((r.get('working_dps',0) for r in runs),default=0)
    memo={}
    groups={}
    for path,r in zip(paths,runs):
        key=r.get('certificate_sha256')
        if key:
            raw=(out/'certificates'/(key+'.bin')).read_bytes()
            assert hashlib.sha256(raw).hexdigest()==key
            if key not in memo:
                m,e=decode(raw)
                memo[key]=score(m,e,precision)
            r.update(memo[key])
            save(path,r)
        digits=r['matching_digits']
        groups.setdefault(path.stem.split('-',1)[1],[]).append(digits)
        print(path.stem,f'{digits:,} certified digits',flush=True)
    summary={k:dict(trials=len(v),scores=v,best=max(v),median=statistics.median(v),minimum=min(v),
                    mean_digits_per_second=statistics.mean(v)/10) for k,v in groups.items()}
    save(out/'summary.json',summary)
    print(summary,flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('action',choices=['profile','run','verify'])
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--schedule',type=int,nargs='+',default=[2,500000])
    ap.add_argument('--stride',type=int,default=250000)
    ap.add_argument('--workers',type=int,nargs='+',default=[16])
    ap.add_argument('--cancel',type=int,nargs='+',default=[0])
    ap.add_argument('--paired',action='store_true')
    ap.add_argument('--repeats',type=int,default=10)
    args=ap.parse_args()
    if args.action=='profile':
        profile(args,args.out)
    elif args.action=='run':
        run(args,args.out)
    else:
        verify(args.out)
