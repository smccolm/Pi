"""Run fresh ten-second Campbell workers and certify the last on-time dyadic."""
import argparse
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import winreg

from kernel import ROOT,checkpoints
from flint import ctx
import cutoff
from ten_verify import encode,decode,score

BUDGET=10_000_000_000


def save(path,obj):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
    tmp.replace(path)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def run(out,ends,width,groups,workers,repeats,pilot,balanced):
    out.mkdir(parents=True,exist_ok=True)
    certs=out/'certificates'
    certs.mkdir(exist_ok=True)
    if sorted(set(ends))!=ends or ends[0]<=2 or workers<1 or repeats<1:
        raise ValueError('Invalid checkpoint schedule or trial settings')
    plan=dict(backend='native',workers=workers,implementation='Campbell finite C/FLINT rectangular splitting',
              settings=dict(workers=workers,block=width,groups=groups,balanced=balanced),schedule=ends,stride=max(512,ends[-1]//8))
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as key:
        cpu=winreg.QueryValueEx(key,'ProcessorNameString')[0].strip()
    config=dict(plan=plan,repeats=repeats,pilot=pilot,budget_ns=BUDGET,cpu=cpu,logical_processors=os.cpu_count(),
                platform=platform.platform(),source='https://arxiv.org/html/2403.07291v1',
                sha256={p.name:sha(p) for p in [ROOT/'campbell.c',ROOT/'campbell.dll',ROOT/'kernel.py',
                    ROOT/'formula.py',ROOT/'run_campbell.py',ROOT.parent/'cutoff.py',ROOT.parent/'ten_verify.py']})
    cp=out/'configuration.json'
    if cp.exists() and json.loads(cp.read_bytes())!=config:
        raise ValueError('Settings changed; choose a new result directory')
    save(cp,config)
    def retain(value,digits):
        raw=encode(value)
        key=hashlib.sha256(raw).hexdigest()
        path=certs/(key+'.bin')
        if not path.exists():
            tmp=path.with_suffix('.tmp')
            tmp.write_bytes(raw)
            tmp.replace(path)
        return dict(certificate_sha256=key)
    runs=[]
    for i in range(1,repeats+1):
        path=out/f'trial-{i:02d}.json'
        if path.exists():
            row=json.loads(path.read_bytes())
        else:
            stamp=datetime.now(timezone.utc).isoformat()
            row=cutoff.timed('Campbell-13260',plan,'incremental',BUDGET,checkpoint_fn=checkpoints,verifier=retain)
            row.update(trial=i,started_utc=stamp)
            save(path,row)
        assert row['deadline_qpc_ns']-row['window_start_qpc_ns']==BUDGET<=row['kill_requested_ns']
        assert row['observed_exit_code']==-15
        assert all(0<c['received_ns']<=BUDGET for c in row['checkpoints'])
        if row['checkpoints']:
            last=row['checkpoints'][-1]
            assert last['steps']==row['steps'] and last['received_ns']==row['last_report_ns']
        if runs:
            assert row['window_start_qpc_ns']>=runs[-1]['deadline_qpc_ns']
        runs.append(row)
        print(f"{i:2d}  N={row.get('steps',0):,}  last receipt {row.get('last_report_ns',0)/1e9:.4f} s",flush=True)
    ctx.threads=workers
    precision=max(r.get('working_dps',0) for r in runs)
    memo={}
    for r in runs:
        key=r.get('certificate_sha256')
        if key:
            raw=(certs/(key+'.bin')).read_bytes()
            assert hashlib.sha256(raw).hexdigest()==key
            if key not in memo:
                m,e=decode(raw)
                memo[key]=score(m,e,precision)
            r.update(memo[key])
            assert r['integer_part_matches'] and r['candidate_mismatch_digit']!=r['pi_mismatch_digit']
            save(out/f"trial-{r['trial']:02d}.json",r)
    scores=[r['matching_digits'] for r in runs]
    reference=ROOT.parent/'chudnovsky/y-results/summary.json'
    comparison=json.loads(reference.read_bytes())['ycruncher']
    assert comparison['trials']==10 and comparison['best']==288_988_796
    summary=dict(formula='Campbell r=13260',pilot=pilot,trials=len(runs),seconds_per_trial=10,
                 scores=scores,best=max(scores),median=statistics.median(scores),minimum=min(scores),
                 mean_digits_per_second=statistics.mean(scores)/10,
                 best_trial_terms=runs[scores.index(max(scores))]['steps'],
                 ycruncher_best=comparison['best'],ycruncher_summary_sha256=sha(reference),
                 beat_ycruncher=max(scores)>comparison['best'])
    save(out/'summary.json',summary)
    print(summary,flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--ends',type=int,nargs='+',required=True)
    ap.add_argument('--workers',type=int,default=32)
    ap.add_argument('--width',type=int,default=12)
    ap.add_argument('--groups',type=int,default=64)
    ap.add_argument('--pilot',action='store_true')
    ap.add_argument('--balanced',action=argparse.BooleanOptionalAction,default=True)
    args=ap.parse_args()
    run(args.out,args.ends,args.width,args.groups,args.workers,1 if args.pilot else 10,args.pilot,args.balanced)
