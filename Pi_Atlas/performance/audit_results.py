"""Audit the hard-cutoff records without running or rescoring a candidate implementation."""
import hashlib
import json
import statistics
import sys
from pathlib import Path
import gmpy2 as g
from flint import arb,ctx
import cutoff
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1]
def read(p):return json.loads(p.read_bytes())
def scaled(m,e,scale):
    p=m*scale
    return p<<e if e>=0 else p>>(-e)

def audit_trial(t):
    if t['budget_ns']!=10**9 or t['deadline_qpc_ns']-t['window_start_qpc_ns']!=10**9:
        raise ValueError('Incorrect time window')
    if not 10**9<=t['kill_requested_ns']<=t['joined_ns'] or t['observed_exit_code'] not in (-15,65536):
        raise ValueError('Missing cutoff termination')
    records=t['checkpoints']
    times=[r['received_ns'] for r in records]
    if len(records)!=t['checkpoint_count'] or times!=sorted(set(times)) or any(x<=0 or x>10**9 for x in times):
        raise ValueError('Invalid checkpoint ledger')
    if t['cpu_seconds']<0 or t['average_cpu_cores']!=t['cpu_seconds']/(t['budget_ns']/1e9):
        raise ValueError('CPU accounting differs from trial budget')
    if not records:
        if t['status']!='no checkpoint' or t['matching_digits']!=0:raise ValueError('Invalid empty window')
        return
    last=records[-1]
    if last['received_ns']!=t['last_report_ns'] or any(last[k]!=t[k] for k in ('steps','working_dps','work')):
        raise ValueError('Scored value is not the last accepted report')
    d=t['matching_digits'];z=t['value_dyadic'];m=g.mpz(z['mantissa']);e=z['exponent']
    if (abs(m).bit_length()+8)//8!=last['bytes'] or t['precision_capped'] or t['verification_ceiling']<=d:
        raise ValueError('Incorrect checkpoint payload or capped prefix')
    scale=g.mpz(10)**(d+1)
    candidate=scaled(m,e,scale)
    with ctx.workdps(d+48):
        ref=arb.pi()
        edges=[]
        for endpoint in (ref.lower(),ref.upper()):
            a,b=endpoint.man_exp();edges.append(scaled(g.mpz(int(a)),int(b),scale))
        with g.context(precision=ctx.prec):
            a,b=g.const_pi().as_mantissa_exp()
            mpfr=scaled(a,int(b),scale)
    if not edges[0]==edges[1]==mpfr:raise ValueError('References disagree')
    if candidate==mpfr or (d>0 and candidate//10!=mpfr//10):raise ValueError('Wrong first mismatch')

def main(folder):
    data=read(folder/'all_results.json');env=read(folder/'environment.json')
    expected={e['id'] for e in read(ROOT/'catalogue.json')['entries']}
    summary={r['id']:r for r in data['rows']}
    if env!=data['environment'] or cutoff.digest()!=env['cutoff_sha256']:raise ValueError('Runner provenance mismatch')
    import benchmark
    if env['gpu']:
        import gpu
        benchmark.GPU_INFO=gpu.initialize()
    current=benchmark.environment()
    identity=('platform','python','cpu','available_logical_cpus','physical_cores','ram_bytes','flint','python_flint',
              'gmp','mpfr','gmpy2','numpy','numba','implementation_sha256','gpu')
    if any(current[k]!=env[k] for k in identity):raise ValueError('Recorded host differs from the audit machine')
    if set(summary)!=expected or len(data['rows'])!=len(expected) or {p.stem for p in folder.glob('PI-*.json')}!=expected:
        raise ValueError('Incomplete catalogue')
    finite=read(ROOT/'performance/validation.json')
    if finite['failures'] or {r['id'] for r in finite['rows'] if r['ok']}!=expected:raise ValueError('Finite validation incomplete')
    streamed=read(ROOT/'performance/stream_validation.json');admitted={(r['id'],r['backend']) for r in streamed}
    hashes={};intervals=[];nrun=0
    for ident in sorted(expected):
        raw=(folder/(ident+'.json')).read_bytes();r=json.loads(raw);pub=summary[ident]
        if r['id']!=ident or r['status']!='measured' or len(r['runs'])!=3:raise ValueError(ident+' has missing scored trials')
        if r['strategy']=='stream' and (ident,r['selected']['backend']) not in admitted:raise ValueError('Unvalidated stream '+ident)
        for j,t in enumerate(r['runs']):
            if t['id']!=ident or t['strategy']!=r['strategy'] or any(t[k]!=r['selected'][k] for k in ('backend','workers','implementation')):
                raise ValueError('Wrong scored configuration '+ident)
            try:audit_trial(t)
            except Exception as exc:raise RuntimeError(f'{ident} trial {j+1}') from exc
            if cutoff.compact(t)!=pub['runs'][j]:raise ValueError('Published trial differs '+ident)
            intervals.append((t['window_start_qpc_ns'],t['window_start_qpc_ns']+t['joined_ns']))
            nrun+=1
        for p in r['pilots']:
            if 'run' in p:
                t=p['run']
                intervals.append((t['window_start_qpc_ns'],t['window_start_qpc_ns']+t['joined_ns']))
        digits=[t['matching_digits'] for t in r['runs']]
        if r['median_cpu_cores']!=statistics.median(t['average_cpu_cores'] for t in r['runs']):raise ValueError('Incorrect median CPU use')
        for key,v in [('median_digits',statistics.median(digits)),('maximum_digits',max(digits)),('minimum_digits',min(digits))]:
            if r[key]!=v or pub[key]!=v:raise ValueError('Incorrect aggregate '+ident)
        hashes[ident]=hashlib.sha256(raw).hexdigest()
    intervals.sort()
    if any(b[0]<a[1] for a,b in zip(intervals,intervals[1:])):raise ValueError('Overlapping worker windows')
    # Check the previously flagged formula against the original direct evaluator at four finite truncations.
    sys.path.insert(0,str(ROOT))
    import engine,fast_engine,benchmark
    diagnostics=[]
    for n in (8,32,128,512):
        dps=n+80
        direct,_=engine.compute('PI-HYP-026',n,dps,seconds=30)
        opt,_=fast_engine.evaluate('PI-HYP-026',n,dps)
        with ctx.workdps(dps):
            if not abs(opt-arb(engine.context(dps+20).nstr(direct,dps)))<arb(10)**(-dps+8):raise ValueError('PI-HYP-026 finite check')
        diagnostics.append(dict(steps=n,matching_digits=benchmark.verify(opt.mid(),dps)['matching_digits']))
    fast_engine.close()
    result=dict(entries=len(expected),verified_trials=nrun,scored_and_pilot_windows=len(intervals),
                nonoverlap_checked=True,live_host_verified_utc=datetime.now(timezone.utc).isoformat(),
                catalogue_sha256=hashlib.sha256((ROOT/'catalogue.json').read_bytes()).hexdigest(),
                throughput_calibration_sha256=hashlib.sha256((ROOT/'performance/local_results/all_results.json').read_bytes()).hexdigest(),
                stream_pairs_checked=len(streamed),pi_hyp_026_finite_checks=diagnostics,sha256=hashes)
    (folder/'audit.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print('Audited',nrun,'exact final outputs and',len(intervals),'non-overlapping one-second windows.')

if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'performance/cutoff_results')
