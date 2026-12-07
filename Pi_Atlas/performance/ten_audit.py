"""Audit the ten-second windows and verify every distinct certificate's decimal text."""
from datetime import datetime,timezone
from functools import lru_cache
import hashlib
import json
import struct

from flint import arb,ctx,fmpz
import gmpy2 as g
from ten_study import BUDGET,FILES,HERE,OUT,REPEATS,read,save
import fast_engine


def at_scale(m,e,scale):
    a=m*scale
    return a*2**e if e>=0 else a >> -e


@lru_cache(maxsize=8)
def scale_for(p):
    return fmpz(10)**p


def reference_text(maximum):
    d=maximum+1
    s=scale_for(d)
    with ctx.workdps(d+64):
        ref=arb.pi()
        def at(x):
            m,e=x.man_exp()
            return at_scale(m,int(e),s)
        lo,hi=map(at,(ref.lower(),ref.upper()))
        context=g.context(precision=ctx.prec)
        with context:
            m,e=g.const_pi().as_mantissa_exp()
            independent=at_scale(fmpz(int(m)),int(e),s)
        assert lo==hi==independent
    return str(lo)


def audit():
    env=read(OUT/'environment.json')
    for f in FILES:
        assert hashlib.sha256((HERE/f).read_bytes()).hexdigest()==env['source_sha256'][f],f
    entries=fast_engine.ENTRIES
    assert {p.stem for p in OUT.glob('PI-*.json')}==set(entries)
    pre=read(OUT/'preflight.json')
    assert set(pre['validated_formula_ids'])==set(entries)
    windows=[]
    certificates={}
    jitter=[]
    misses=0
    pilot_failures=[]
    empty=0
    finished=[]
    rows=[]
    for ident in sorted(entries):
        row=read(OUT/(ident+'.json'))
        assert row['id']==ident and len(row['runs'])==REPEATS
        assert len(row['pilots'])==2
        scored=row['runs']
        assert row['best']==max(r['matching_digits'] for r in scored)
        for kind,items in [('pilot',row['pilots']),('trial',scored)]:
            for j,stored in enumerate(items,1):
                path=OUT/'windows'/ident/f'{kind}-{j:02}.json'
                assert read(path)==stored
                if 'error' in stored:
                    assert kind=='pilot'
                    pilot_failures.append([ident,j,stored['error']])
                    continue
                r=stored['run'] if kind=='pilot' else stored
                assert r['id']==ident and r['observed_exit_code']==-15
                assert r['budget_ns']==r['deadline_qpc_ns']-r['window_start_qpc_ns']==BUDGET
                assert r['joined_ns']>=r['kill_requested_ns']>=BUDGET
                windows.append((r['window_start_qpc_ns'],r['deadline_qpc_ns'],ident,kind,j))
                times=[c['received_ns'] for c in r['checkpoints']]
                assert times==sorted(times) and all(0<=t<=BUDGET for t in times)
                assert len(times)==r['checkpoint_count']
                if kind=='trial':
                    misses+=r['rejected_late_messages']
                    empty+=int(not times)
                    jitter.append((r['kill_requested_ns']-BUDGET)/1e6)
                    finished.append(r['finished_utc'])
                if not times:
                    assert r['matching_digits']==0 and r['last_report_ns'] is None
                    continue
                assert r['last_report_ns']==times[-1]
                last=r['checkpoints'][-1]
                assert all(last[k]==r[k] for k in ['steps','working_dps','work'])
                key=r['certificate_sha256']
                if key in certificates:
                    assert certificates[key]['matching_digits']==r['matching_digits']
                certificates[key]=r
        rows.append(row)
    windows.sort()
    assert all(a[1]<=b[0] for a,b in zip(windows,windows[1:]))
    digits=reference_text(max(t['matching_digits'] for t in certificates.values()))
    for key,r in certificates.items():
        raw=(OUT/'certificates'/(key+'.bin')).read_bytes()
        assert len(raw)==r['certificate_bytes'] and hashlib.sha256(raw).hexdigest()==key
        e,=struct.unpack_from('<q',raw)
        m=fmpz(int.from_bytes(raw[8:],'little',signed=True))
        d=r['matching_digits']
        short=str(at_scale(m,e,scale_for(d+1)))
        if not r['integer_part_matches']:
            assert d==0 and (len(short)!=2 or short[0]!='3')
        else:
            assert len(short)==d+2 and short[:d+1]==digits[:d+1] and short[-1]!=digits[d+1],key
            assert int(short[-1])==r['candidate_mismatch_digit'] and int(digits[d+1])==r['pi_mismatch_digit']
    audit=dict(entries=len(rows),scored_trials=len(rows)*REPEATS,pilot_windows=len(windows)-len(rows)*REPEATS,
               failed_pilots=pilot_failures,unique_certificates=len(certificates),rejected_late_messages=misses,
               zero_publication_trials=empty,kill_jitter_ms_median=sorted(jitter)[len(jitter)//2],
               kill_jitter_ms_max=max(jitter),all_windows_nonoverlapping=True,
               experiment_finished_utc=max(finished),audited_utc=datetime.now(timezone.utc).isoformat())
    save(OUT/'audit.json',audit)
    return rows,env,audit


if __name__=='__main__':
    _,_,summary=audit()
    print(json.dumps(summary,indent=2))

