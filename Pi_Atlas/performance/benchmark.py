"""Calibrate each implementation, then measure fresh one-second-eligible outputs.

No calibrated number, partial sum or reference digits are reused in a scored run.
Only algorithm choice, work count, precision and worker count are retained.
"""
import argparse,csv,json,math,os,platform,statistics,sys,time,traceback,hashlib
from functools import lru_cache
from datetime import datetime, timezone
import subprocess
from pathlib import Path
import psutil,gmpy2 as g,flint
from flint import arb,ctx
import fast_engine as fast
import native,loops

HERE=Path(__file__).resolve().parent
ITER={'agm':2,'cubic':3,'quartic':4,'nonic':9}
SLOW={'leibniz','nilakantha','basel','eta','wallis','brouncker','madhava_correction','saha'}
COMPILED={'leibniz','nilakantha','basel','eta','wallis','brouncker','integral_atan','integral_circle','integral_gaussian','integral_dalzell','integral_log'}
PROFILES=json.loads((fast.ROOT/'results/all_profiles.json').read_text())['rows']
GPU_INFO=None

def settings(ident,work,backend):
    e=fast.ENTRIES[ident];k=e['kind'];p=e['params'];w=max(1,int(work))
    if k in SLOW or k.startswith('integral_') or ident in ['PI-ARC-015','PI-BIN-002','PI-HYP-141']:
        d=math.ceil(2*math.sqrt(w)+40) if k=='integral_gaussian' and backend=='native' else math.ceil(12*math.log10(w+1)+40)
        return w,d
    if k in ITER:return max(2,math.ceil(math.log(w+1,ITER[k]))+2),w+20
    if k in ['archimedes','viete']:return math.ceil(w/.6)+3,w+25
    if k in ['atan_cf','asin_cf']:return math.ceil(w/(.75 if k=='atan_cf' else .5))+4,w+25
    if k in ['halfangle','nested','growing','halfangle_asin']:
        if k=='growing':n=math.ceil((-p['offset']+math.sqrt(p['offset']**2+4*w/.60206))/2)
        else:n=math.ceil(w/(.60206*(p['depth']+1)))
        return max(1,n),w+40
    rate=e.get('asymptotic_digits_per_step')
    if not rate or rate<=0:
        r=[x for x in PROFILES if x['id']==ident];rate=max(.1,(r[-1]['absolute_digits']-r[0]['absolute_digits'])/7)
    return max(2,math.ceil((w+10)/rate)+3),w+30

def scaled_floor(m, e, scale):
    product = m * scale
    return product << e if e >= 0 else product >> -e

@lru_cache(maxsize=6)
def reference_digits(places):
    scale = flint.fmpz(10) ** places
    guard = 40
    while True:
        with ctx.workdps(places + guard):
            ref = arb.pi()
            bounds = []
            for endpoint in (ref.lower(), ref.upper()):
                m, e = endpoint.man_exp()
                bounds.append(scaled_floor(m, int(e), scale))
            if bounds[0] == bounds[1]:
                with g.context(precision=ctx.prec):
                    m, e = g.const_pi().as_mantissa_exp()
                    if scaled_floor(flint.fmpz(int(m)), int(e), scale) != bounds[0]:
                        raise ArithmeticError('Independent references disagree at verification scale')
                return scale, str(bounds[0]), ref
        guard *= 2

def verify(value, dps):
    start = time.perf_counter()
    if not value.is_finite():
        raise ArithmeticError('Nonfinite candidate')
    mantissa, exponent = value.man_exp()
    exponent = int(exponent)
    places = dps + 80
    while True:
        scale, digits, reference = reference_digits(places)
        xs = str(scaled_floor(mantissa, exponent, scale))
        if len(xs) != len(digits) or xs[0] != digits[0]:
            prefix = 0
            break
        if xs != digits:
            lo, hi = 1, len(xs)
            while hi - lo > 1:
                mid = (hi + lo) // 2
                if xs[:mid] == digits[:mid]:
                    lo = mid
                else:
                    hi = mid
            prefix = lo - 1
            break
        places *= 2
    with ctx.workdps(places+40):
        error = abs(value - reference).upper()
    with ctx.workdps(40):
        absolute = max(0, int((-error.log() / arb(10).log()).floor().unique_fmpz()))
    return dict(matching_digits=prefix, absolute_digits=absolute, verification_ceiling=places,
                precision_capped=False, verification_seconds=time.perf_counter()-start,
                verification_status='Arb certified through first mismatch; independent MPFR agrees',
                value_prefix=xs[0]+'.'+xs[1:101],
                value_dyadic={'mantissa':str(mantissa),'exponent':exponent})

def trial(ident,work,backend,workers,check=False):
    n,dps=settings(ident,work,backend)
    # Resource bound is explicit and independent of a formula-specific digit cap.
    if dps>10_000_000 or n>2**50:raise MemoryError('Run exceeds declared 10M working digits / 2^50 steps resource guard')
    startcpu=time.process_time();start=time.perf_counter()
    value,label=fast.evaluate(ident,n,dps,workers,backend)
    # Materialize the candidate number before stopping the compute clock.
    value=value.mid()
    elapsed=time.perf_counter()-start;cpu=time.process_time()-startcpu
    row=dict(id=ident,work=int(work),steps=n,working_dps=dps,backend=backend,implementation=label,workers=workers,
             compute_seconds=elapsed,cpu_seconds=cpu,average_cpu_cores=cpu/elapsed,within_one_second=elapsed<=1)
    if check:row.update(verify(value,dps))
    return row

def calibrate(ident,backend,workers,seed=256,target=.90):
    w=seed;trace=[];best=None
    for j in range(18):
        r=trial(ident,w,backend,workers);trace.append({k:v for k,v in r.items() if k!='value_dyadic'})
        if r['compute_seconds']<=target:
            if best is None or r['work']>best['work']:best=r
        if .84<=r['compute_seconds']<=.95:
            best=r;break
        factor=max(.2,min(12,(target/max(r['compute_seconds'],1e-5))**.75))
        new=max(1,int(w*factor))
        if new==w:break
        w=new
    if best is None:
        best=trial(ident,max(1,w//2),backend,workers)
    return best,trace

def run_one(ident,repeats):
    e=fast.ENTRIES[ident];k=e['kind'];variants=[]
    if k=='wallis':backends=['compiled']
    elif k in COMPILED:backends=['native','compiled']
    else:backends=['native']
    if GPU_INFO and k in COMPILED and k!='brouncker':backends.append('cuda')
    for backend in backends:
        # Dependent MPFR chains have no independent outer work to distribute.
        parallel=backend=='compiled' or ident in fast.PLANS or k in ['hyper','factorial4','borwein25','machin','euler_machin','rational_blocks','bbp','bellard','base4','atan_cf','asin_cf','brouncker','trinomial']
        physical=psutil.cpu_count(logical=False) or fast.CPUS
        thread_options=[1,min(physical,fast.CPUS),fast.CPUS] if parallel and backend!='cuda' else [1]
        seed=256
        for workers in dict.fromkeys(thread_options):
            try:
                plan,trace=calibrate(ident,backend,workers,seed)
                seed=plan['work']
                candidate=trial(ident,plan['work'],backend,workers,True)
                for attempt in range(4):
                    if candidate['within_one_second']:break
                    trace.append({k:v for k,v in candidate.items() if k!='value_dyadic'})
                    plan=trial(ident,max(1,int(candidate['work']*.85/max(1,candidate['compute_seconds']))),backend,workers)
                    candidate=trial(ident,plan['work'],backend,workers,True)
                variants.append(dict(plan=plan,calibration=trace,candidate=candidate))
            except Exception as ex:variants.append(dict(backend=backend,workers=workers,error=repr(ex)))
    good=[v for v in variants if v.get('candidate',{}).get('within_one_second') and 'matching_digits' in v['candidate']]
    if not good:return dict(id=ident,name=e['name'],status='no eligible calibrated result',variants=variants)
    good.sort(key=lambda v:(v['candidate']['matching_digits'],-v['candidate']['compute_seconds']),reverse=True)
    selected=good[0]['plan'];runs=[]
    for repeat in range(repeats):runs.append(trial(ident,selected['work'],selected['backend'],selected['workers'],True))
    counts=[r['matching_digits'] if r['within_one_second'] else 0 for r in runs]
    cleanvariants=[]
    for v in variants:
        if 'candidate' in v:v['candidate'].pop('value_dyadic',None)
        cleanvariants.append(v)
    return dict(id=ident,name=e['name'],family=e['family'],status='measured',median_digits=int(statistics.median(counts)),
                minimum_digits=min(counts),maximum_digits=max(counts),deadline_misses=sum(not r['within_one_second'] for r in runs),
                median_compute_seconds=statistics.median(r['compute_seconds'] for r in runs),
                median_cpu_cores=statistics.median(r['average_cpu_cores'] for r in runs),selected=selected,runs=runs,variants=cleanvariants)

def environment():
    cpu=platform.processor()
    if os.name == 'nt':
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as key:
            cpu=winreg.QueryValueEx(key,'ProcessorNameString')[0].strip()
    if Path('/proc/cpuinfo').exists():
        for line in Path('/proc/cpuinfo').read_text().splitlines():
            if line.startswith('model name'):cpu=line.split(':',1)[1].strip();break
    digest=hashlib.sha256()
    for name in ['native.py','fast_engine.py','loops.py','plans.json','gpu.py','benchmark.py']:
        digest.update((HERE/name).read_bytes())
    import numba, numpy
    return dict(platform=platform.platform(),python=platform.python_version(),cpu=cpu,available_logical_cpus=fast.CPUS,
                physical_cores=psutil.cpu_count(logical=False), numpy=numpy.__version__, numba=numba.__version__, gmpy2=g.version(),
                ram_bytes=psutil.virtual_memory().total,flint=flint.__FLINT_VERSION__,python_flint=flint.__version__,gmp=g.mp_version(),mpfr=g.mpfr_version(),
                implementation_sha256=digest.hexdigest(),
                gpu=GPU_INFO,host_scope='This machine only; not a prediction for another PC',timing='one-second wall-clock eligibility; process initialized and compiled first; fresh formula setup included; verification excluded',
                precision_guard=10_000_000,steps_guard=2**50)

def main():
    global GPU_INFO
    ap=argparse.ArgumentParser();ap.add_argument('--ids',nargs='*');ap.add_argument('--repeats',type=int,default=3);ap.add_argument('--output',default=str(HERE/'results'));args=ap.parse_args()
    out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    native.self_check();loops.warm(fast.CPUS)
    try:
        import gpu
        GPU_INFO=gpu.initialize();print('CUDA validated:',GPU_INFO,flush=True)
    except ImportError:print('CUDA package absent; CPU backends available.',flush=True)
    except Exception as ex:print('CUDA not admitted:',repr(ex),flush=True)
    env=environment();previous=out/'environment.json'
    if previous.exists():
        old=json.loads(previous.read_text())
        for field in ['cpu','available_logical_cpus','platform','python','flint','gmp','mpfr','gpu','implementation_sha256']:
            if field in old and old[field]!=env[field]:raise RuntimeError('Resume environment differs at '+field+'. Use a new output folder for this measurement.')
    env['started_utc']=old['started_utc'] if previous.exists() else datetime.now(timezone.utc).isoformat()
    previous.write_text(json.dumps(env,indent=2))
    ids=args.ids or list(fast.ENTRIES)
    for i,ident in enumerate(ids):
        dest=out/(ident+'.json')
        if dest.exists():print(f'{i+1}/{len(ids)} {ident} retained',flush=True);continue
        started=time.perf_counter()
        try:r=run_one(ident,args.repeats)
        except Exception as ex:r=dict(id=ident,status='failed',error=repr(ex),traceback=traceback.format_exc())
        temp=dest.with_suffix('.tmp')
        temp.write_text(json.dumps(r,indent=2));temp.replace(dest)
        print(f'{i+1}/{len(ids)} {ident}: {r.get("median_digits",r["status"])} digits; elapsed {time.perf_counter()-started:.1f}s',flush=True)
    rows=[json.loads(p.read_text()) for p in sorted(out.glob('PI-*.json'))]
    compact=[]
    for r in rows:
        r=json.loads(json.dumps(r))
        for x in r.get('runs',[]):x.pop('value_dyadic',None)
        compact.append(r)
    (out/'all_results.json').write_text(json.dumps(dict(environment=env,rows=compact),indent=2))
    with (out/'One_Second_Results.csv').open('w',newline='',encoding='utf-8-sig') as f:
        cols=['id','name','family','status','median_digits','minimum_digits','maximum_digits','deadline_misses','median_compute_seconds','median_cpu_cores']
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows({k:r.get(k,'') for k in cols} for r in rows)
if __name__=='__main__':
    try:main()
    finally:fast.close()
