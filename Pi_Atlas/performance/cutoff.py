"""Windows hard-stop experiment. Only complete messages received by the controller before the deadline count."""
import argparse
import ctypes as C
from ctypes import wintypes
from datetime import datetime,timezone
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import statistics
import struct
import threading
import time
import traceback

HERE=Path(__file__).resolve().parent
HEADER=struct.Struct('<Qqqq')  # steps, requested dps, work, exact binary exponent
BUDGET_NS=1_000_000_000

def read(p):return json.loads(p.read_bytes())

def write(p,obj):
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2),encoding='utf8');tmp.replace(p)

def worker(conn,ident,plan,mode,checkpoint_fn=None):
    try:
        import streams
        import native
        native.self_check()
        if plan['backend']=='cuda':
            import gpu
            gpu.initialize()
            if mode=='stream':streams.initialize_gpu_range()
        if plan['backend']=='compiled':
            import loops
            loops.warm(plan['workers'])
        streams.ctx.threads=plan['workers']
        conn.send(('ready',os.getpid()))
        start=conn.recv()
        delay=(start-time.perf_counter_ns())/1e9
        if delay>0:time.sleep(delay)
        while time.perf_counter_ns()<start:pass
        last=0
        checkpoints = checkpoint_fn or streams.checkpoints
        for value,n,d,work in checkpoints(ident,plan,mode):
            if n<last:continue
            if not value.is_finite():raise ArithmeticError('Nonfinite checkpoint')
            m,e=value.mid().man_exp()
            z=int(m);size=(abs(z).bit_length()+8)//8
            conn.send_bytes(HEADER.pack(n,d,work,int(e))+z.to_bytes(size,'little',signed=True))
            last=n
        raise RuntimeError('Worker returned before cutoff')
    except (BrokenPipeError,EOFError):pass
    except BaseException:
        try:conn.send_bytes(b'ERROR '+traceback.format_exc().encode('utf8'))
        except OSError:pass
    finally:conn.close()

kernel=C.WinDLL('kernel32',use_last_error=True) if os.name=='nt' else None
if kernel:
    kernel.GetProcessTimes.argtypes=[wintypes.HANDLE]+[C.POINTER(wintypes.FILETIME)]*4
    kernel.GetProcessTimes.restype=wintypes.BOOL
def cpu_time(handle):
    fields=[wintypes.FILETIME() for _ in range(4)]
    if not kernel.GetProcessTimes(handle,*[C.byref(f) for f in fields]):raise C.WinError(C.get_last_error())
    return sum((f.dwHighDateTime<<32)+f.dwLowDateTime for f in fields[2:])*1e-7

def timed(ident,plan,mode,budget_ns=BUDGET_NS,*,checkpoint_fn=None,verifier=None):
    import benchmark as b
    from flint import arb,ctx,fmpz
    parent,child=mp.get_context('spawn').Pipe()
    proc=mp.get_context('spawn').Process(target=worker,args=(child,ident,plan,mode,checkpoint_fn))
    proc.start();child.close();timer=None
    try:
        if not parent.poll(60):raise TimeoutError('Worker initialization timed out')
        ready=parent.recv_bytes()
        if ready.startswith(b'ERROR '):raise RuntimeError(ready.decode())
        import pickle
        state,pid=pickle.loads(ready)
        if state!='ready':raise RuntimeError('Worker not ready')
        baseline=cpu_time(proc.sentinel)
        start=time.perf_counter_ns()+25_000_000
        deadline=start+budget_ns;kill={}
        def stop():
            time.sleep(max(0,(deadline-time.perf_counter_ns())/1e9-.00030))
            while time.perf_counter_ns()<deadline:pass
            kill['requested_ns']=time.perf_counter_ns()
            proc.terminate()
        timer=threading.Thread(target=stop);timer.start()
        parent.send(start)
        records=[];last=None;late=0;failure=None
        while True:
            try:packet=parent.recv_bytes()
            except (OSError,EOFError):break
            received=time.perf_counter_ns()
            if received>deadline:
                late+=1;continue
            if packet.startswith(b'ERROR '):
                failure=packet.decode();break
            n,d,w,e=HEADER.unpack_from(packet)
            if len(packet)==HEADER.size:raise RuntimeError('Empty checkpoint')
            records.append(dict(received_ns=received-start,steps=n,working_dps=d,work=w,
                                bytes=len(packet)-HEADER.size))
            last=packet
        timer.join();proc.join()
        physical=time.perf_counter_ns()
        cpu=cpu_time(proc.sentinel)-baseline
        if failure:raise RuntimeError(failure)
        if proc.exitcode not in (-15,65536,1):
            raise RuntimeError('Unexpected worker exit code '+str(proc.exitcode))
        row=dict(id=ident,backend=plan['backend'],implementation=plan['implementation'],workers=plan['workers'],
                 strategy=mode,budget_ns=budget_ns,window_start_qpc_ns=start,deadline_qpc_ns=deadline,
                 pid=pid,kill_requested_ns=kill['requested_ns']-start,joined_ns=physical-start,
                 observed_exit_code=proc.exitcode,cpu_seconds=cpu,average_cpu_cores=cpu/(budget_ns/1e9),
                 rejected_late_messages=late,checkpoint_count=len(records),checkpoints=records)
        if last is None:
            return dict(row,status='no checkpoint',matching_digits=0,last_report_ns=None)
        n,d,w,e=HEADER.unpack_from(last)
        mantissa=int.from_bytes(memoryview(last)[HEADER.size:],'little',signed=True)
        with ctx.workprec(max(64,abs(mantissa).bit_length()+4)):
            value=arb((fmpz(mantissa),e))
        row.update(status='published',steps=n,working_dps=d,work=w,last_report_ns=records[-1]['received_ns'])
        # A dyadic with a tiny nominal precision can still contain a longer true prefix.
        row.update((verifier or b.verify)(value,d))
        return row
    finally:
        if timer and timer.is_alive():timer.join()
        if proc.is_alive():proc.terminate()
        proc.join();parent.close();proc.close()

def compact(run):
    return {k:v for k,v in run.items() if k!='value_dyadic'}

def choices(source):
    from streams import can_stream,fast
    e=fast.ENTRIES[source['id']]
    selected=source['selected']
    trials=[(selected,'batch'),(selected,'stream' if can_stream(e,selected) else 'staged')]
    by_backend={}
    for v in source['variants']:
        c=v.get('candidate')
        if c and c['within_one_second'] and c['backend']!=selected['backend']:
            rank=(c['matching_digits'],-c['compute_seconds'])
            if c['backend'] not in by_backend or rank>by_backend[c['backend']][0]:
                by_backend[c['backend']]=(rank,c)
    for _,c in by_backend.values():
        trials.append((c,'stream' if can_stream(e,c) else 'batch'))
    return [(dict((k,p[k]) for k in ('backend','workers','work','steps','working_dps','implementation')),m) for p,m in trials]

def measure(source):
    ident=source['id'];pilots=[]
    for plan,mode in choices(source):
        try:
            run=timed(ident,plan,mode)
            pilots.append(dict(plan=plan,mode=mode,run=compact(run)))
        except Exception as exc:pilots.append(dict(plan=plan,mode=mode,error=repr(exc)))
    good=[p for p in pilots if p.get('run',{}).get('status')=='published']
    if not good:raise RuntimeError('No publishable pilot: '+str(pilots)[:2500])
    choice=max(good,key=lambda p:(p['run']['matching_digits'],p['run']['checkpoint_count']))
    plan=choice['plan'];mode=choice['mode']
    runs=[timed(ident,plan,mode) for _ in range(3)]
    scores=[r['matching_digits'] for r in runs]
    return dict(id=ident,name=source['name'],family=source['family'],status='measured',selected=plan,
                strategy=mode,median_digits=statistics.median(scores),minimum_digits=min(scores),maximum_digits=max(scores),
                median_cpu_cores=statistics.median(r['average_cpu_cores'] for r in runs),
                runs=runs,pilots=pilots)

def digest():
    h=hashlib.sha256()
    for name in ('cutoff.py','streams.py','fast_engine.py','native.py','loops.py','gpu.py','benchmark.py','plans.json'):
        h.update((HERE/name).read_bytes())
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--ids',nargs='*');ap.add_argument('--output',type=Path,default=HERE/'cutoff_results')
    args=ap.parse_args();out=args.output;out.mkdir(exist_ok=True,parents=True)
    prev=HERE/'local_results';source=read(prev/'all_results.json')
    env=dict(source['environment'],protocol='One second of continuous execution per trial; last complete dyadic received by the parent before the QPC cutoff. Each worker is terminated.',cutoff_sha256=digest())
    metadata=out/'environment.json'
    if metadata.exists():
        saved=read(metadata)
        if saved['cutoff_sha256']!=env['cutoff_sha256']:raise RuntimeError('New runner revision requires a fresh output directory')
        env=saved
    else:
        env['calibration_started_utc']=env.pop('started_utc');env['started_utc']=datetime.now(timezone.utc).isoformat();write(metadata,env)
    wanted=set(args.ids) if args.ids else None
    rows=[r for r in source['rows'] if wanted is None or r['id'] in wanted]
    for i,r in enumerate(rows,1):
        path=out/(r['id']+'.json')
        if path.exists():continue
        result=measure(r);write(path,result)
        print(f"{i}/{len(rows)} {r['id']} {result['median_digits']:,} digits ({result['strategy']})",flush=True)
    allrows=[read(p) for p in sorted(out.glob('PI-*.json'))]
    for r in allrows:r['runs']=[compact(t) for t in r['runs']]
    write(out/'all_results.json',dict(environment=env,rows=allrows))

if __name__=='__main__':main()
