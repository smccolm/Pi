"""Recheck saved exact output numbers without changing any compute measurement."""
import json,statistics,sys,csv,time
from pathlib import Path
from flint import arb,ctx,fmpz
import benchmark as b

def main(folder):
    root=Path(folder);rows=[]
    for file in sorted(root.glob('PI-*.json')):
        r=json.loads(file.read_text())
        for run in r.get('runs',[]):
            if not run.get('precision_capped', True) and run.get('verification_ceiling',0)>run['matching_digits']:continue
            z=run['value_dyadic']
            with ctx.workdps(run['working_dps']+110):v=arb((fmpz(z['mantissa']),z['exponent']))
            original=run['verification_seconds'];checked=b.verify(v,run['working_dps']);run.update(checked)
            run['initial_verification_seconds']=original
        if r.get('runs'):
            counts=[x['matching_digits'] if x['within_one_second'] else 0 for x in r['runs']]
            r.update(median_digits=int(statistics.median(counts)),minimum_digits=min(counts),maximum_digits=max(counts))
        file.write_text(json.dumps(r,indent=2))
        for x in r.get('runs',[]):x.pop('value_dyadic',None)
        rows.append(r)
    env=json.loads((root/'environment.json').read_text())
    env['verification_refinement']='Capped saved dyadics were checked through the first mismatch. Original compute provenance and times retained.'
    (root/'environment.json').write_text(json.dumps(env,indent=2))
    (root/'all_results.json').write_text(json.dumps(dict(environment=env,rows=rows),indent=2))
    cols=['id','name','family','status','median_digits','minimum_digits','maximum_digits','deadline_misses','median_compute_seconds','median_cpu_cores']
    with (root/'One_Second_Results.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows({k:r.get(k,'') for k in cols} for r in rows)
    print('Exact saved outputs reverified:',len(rows))
if __name__=='__main__':
    try:main(sys.argv[1] if len(sys.argv)>1 else Path(__file__).parent/'results')
    finally:b.fast.close()
