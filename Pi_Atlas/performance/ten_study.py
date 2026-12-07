"""Run serial, restartable ten-second measurements, persisting every completed window."""
import argparse
from datetime import datetime,timezone
import hashlib
import json
import math
import msvcrt
from pathlib import Path
import statistics
import time

import benchmark
import cutoff
import fast_engine as fast
import gpu
import native
import streams
import ten_kernels as kernels
from ten_verify import CertificateStore

HERE=Path(__file__).resolve().parent
OUT=HERE/'ten_second_results'
BUDGET=10_000_000_000
REPEATS=10
FILES=['ten_study.py','ten_kernels.py','ten_verify.py','cutoff.py','streams.py','native.py',
       'fast_engine.py','benchmark.py','loops.py','gpu.py','plans.json','../catalogue.json','../results/all_profiles.json']


def utc():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    return json.loads(path.read_bytes())


def save(path,obj):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False),encoding='utf8')
    tmp.replace(path)


def plans(ident,history):
    e=fast.ENTRIES[ident]
    kind=e['kind']
    old=history.get(ident,history['PI-ARC-005'])
    seed=old['selected']
    backend=seed['backend']
    workers=seed['workers']
    # Work is precision for geometric series and is a truncation index for slow sums.
    elasticity=.76
    if kind in ('sun_w','trinomial','saha','growing','viete','archimedes'):
        elasticity=.52
    if backend in ('cuda','compiled') or kind=='madhava_correction':
        elasticity=.95
    target=max(16,int(seed['work']*10**elasticity))
    base=dict(backend=backend,workers=workers,target=target,elasticity=elasticity,
              first=.10,kernel='catalogue',implementation=seed['implementation'])
    alternate=dict(base,first=.24)
    if kind in kernels.ANGLES | kernels.DIGITAL:
        alternate.update(kernel='rational',implementation='Integer-polynomial binary splitting per rational component',
                         workers=min(fast.CPUS,16))
        return [(base,'batch'),(alternate,'batch')]
    if kind=='saha':
        alternate.update(kernel='saha',implementation='Incremental rising factorial with a running inverse factorial')
        return [(base,'batch'),(alternate,'stream')]
    if kind in kernels.ROOT_ITERATIONS:
        base.update(first=.65,implementation='MPFR recurrence with completed-update checkpoints')
        alternate.update(first=1.02,implementation=base['implementation'])
        return [(base,'batch'),(alternate,'batch')]
    if streams.can_stream(e,seed):
        return [(base,'batch'),(alternate,'stream')]
    if backend=='native' and (ident in fast.PLANS or kind in ('hyper','factorial4','atan_cf','asin_cf')):
        alternate['workers']=16 if workers!=16 else fast.CPUS
    return [(base,'batch'),(alternate,'batch')]


def run_window(ident,plan,mode,verify):
    begin=utc()
    r=cutoff.timed(ident,plan,mode,BUDGET,checkpoint_fn=kernels.checkpoints,verifier=verify)
    if r['observed_exit_code']!=-15 or r['deadline_qpc_ns']-r['window_start_qpc_ns']!=BUDGET:
        raise RuntimeError('Worker or clock failed to satisfy the hard cutoff')
    if any(c['received_ns']>BUDGET for c in r['checkpoints']):
        raise RuntimeError('Late checkpoint accepted')
    return dict(r,started_utc=begin,finished_utc=utc())


def measure(ident,history,verify):
    directory=OUT/'windows'/ident
    directory.mkdir(parents=True,exist_ok=True)
    candidates=[]
    for index,(plan,mode) in enumerate(plans(ident,history),1):
        path=directory/f'pilot-{index:02}.json'
        if path.exists():
            pilot=read(path)
        else:
            try:
                run=run_window(ident,plan,mode,verify)
                pilot=dict(plan=plan,mode=mode,run=run)
            except Exception as exc:
                pilot=dict(plan=plan,mode=mode,error=repr(exc))
            save(path,pilot)
        candidates.append(pilot)
    viable=[p for p in candidates if p.get('run',{}).get('status')=='published']
    if not viable:
        raise RuntimeError(f'{ident} has no validated pilot: {candidates}')
    selected=max(viable,key=lambda p:(p['run']['matching_digits'],p['run']['checkpoint_count']))
    runs=[]
    for index in range(1,REPEATS+1):
        path=directory/f'trial-{index:02}.json'
        if path.exists():
            run=read(path)
        else:
            run=run_window(ident,selected['plan'],selected['mode'],verify)
            save(path,run)
        runs.append(run)
        print(f"{ident}  {index:2}/{REPEATS}  {run['matching_digits']:,} digits, N={run.get('steps')}",flush=True)
    scores=[r['matching_digits'] for r in runs]
    row=dict(id=ident,name=fast.ENTRIES[ident]['name'],family=fast.ENTRIES[ident]['family'],
             selected=selected['plan'],strategy=selected['mode'],best=max(scores),median=statistics.median(scores),
             minimum=min(scores),runs=runs,pilots=candidates)
    save(OUT/(ident+'.json'),row)


def main():
    args=argparse.ArgumentParser()
    args.add_argument('--ids',nargs='+')
    parsed=args.parse_args()
    OUT.mkdir(exist_ok=True)
    lock=(OUT/'study.lock').open('a+b')
    lock.seek(0)
    msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
    native.self_check()
    benchmark.GPU_INFO=gpu.initialize()
    env=benchmark.environment()
    for key in ('timing','precision_guard','steps_guard','host_scope'):
        env.pop(key,None)
    manifest={p:hashlib.sha256((HERE/p).read_bytes()).hexdigest() for p in FILES}
    meta=OUT/'environment.json'
    if meta.exists():
        saved=read(meta)
        for key in ('platform','cpu','python','gpu','flint','physical_cores'):
            if saved[key]!=env[key]:
                raise RuntimeError('Runtime changed: '+key)
        if saved['source_sha256']!=manifest:
            raise RuntimeError('Measured source changed during the study')
    else:
        save(meta,dict(env,source_sha256=manifest,started_utc=utc(),budget_ns=BUDGET,scored_trials_per_entry=REPEATS,
                       precision_guard=kernels.GUARD_DPS,step_guard=2**56))
    history={r['id']:r for r in read(HERE/'cutoff_results/all_results.json')['rows']}
    ids=parsed.ids or sorted(fast.ENTRIES)
    verify=CertificateStore(OUT/'certificates')
    for i,ident in enumerate(ids,1):
        if (OUT/(ident+'.json')).exists():
            continue
        print(f'{utc()}  {i}/{len(ids)}  {ident}  calibration',flush=True)
        measure(ident,history,verify)
    print('All requested entries complete.',flush=True)


if __name__=='__main__':
    main()

