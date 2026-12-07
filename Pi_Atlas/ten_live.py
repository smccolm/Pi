"""Read only completed, atomically saved trial records for the local dashboard."""
import json
from functools import lru_cache
import statistics


@lru_cache(maxsize=3000)
def cached(path,mtime):
    return json.loads(path.read_bytes())


def load(path):
    return cached(path,path.stat().st_mtime_ns)


def snapshot(root,entries):
    out=root/'performance/ten_second_results'
    final=out/'browser_results.json'
    if final.exists() and (out/'published.json').exists():
        data=load(final)
        return dict(data,total=len(entries),trial_count=data['audit']['scored_trials'],complete=True)
    rows=[]
    for directory in (out/'windows').glob('PI-*'):
        ident=directory.name
        if ident not in entries:continue
        runs=[load(p) for p in sorted(directory.glob('trial-*.json'))]
        if not runs:continue
        e=entries[ident]
        best=max(runs,key=lambda r:r['matching_digits'])
        scores=[r['matching_digits'] for r in runs]
        trials=[dict(trial=j,correct_digits=r['matching_digits'],measured_steps=r.get('steps'),
                     last_report_ms=None if r['last_report_ns'] is None else r['last_report_ns']/1e6,
                     certificate_sha256=r.get('certificate_sha256')) for j,r in enumerate(runs,1)]
        rows.append(dict(id=ident,name=e['name'],family=e['family'],best_digits=max(scores),
                         minimum_digits=min(scores),median_digits=statistics.median(scores),best_digits_per_second=max(scores)/10,
                         measured_steps=best.get('steps'),implementation=best['implementation'],step_definition=e['step'],
                         workers=best['workers'],trials=trials))
    rows.sort(key=lambda r:(-r['best_digits'],-r['median_digits'],r['id']))
    for i,r in enumerate(rows):
        r['rank']=i+1 if not i or rows[i-1]['best_digits']!=r['best_digits'] else rows[i-1]['rank']
    return dict(complete=False,total=len(entries),trial_count=sum(len(r['trials']) for r in rows),
                environment=load(out/'environment.json') if (out/'environment.json').exists() else {},rows=rows)

