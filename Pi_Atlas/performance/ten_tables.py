"""Turn measured trial records into the ranking and machine-readable trial table."""
from collections import defaultdict
import csv
import statistics

from ten_study import OUT,HERE,read,save
from ten_steps import estimate,inner_work,model
import fast_engine as fast


def export(path,rows):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def build(rows,env,audit):
    profiles=defaultdict(list)
    for f in [HERE.parent/'results/all_profiles.json',OUT/'additional_profiles.json']:
        for pt in read(f)['rows']:
            profiles[pt['id']].append(pt)
    ranked=sorted(rows,key=lambda r:(-r['best'],-r['median'],r['id']))
    summary=[]
    trials=[]
    browser=[]
    models={}
    for i,r in enumerate(ranked):
        ident=r['id']
        e=fast.ENTRIES[ident]
        runs=r['runs']
        best=next((t for t in runs if t['matching_digits']==r['best'] and t['status']=='published'),runs[0])
        n=best.get('steps',0)
        fit=model(e,profiles[ident])
        models[ident]=fit
        rank=i+1 if i==0 or r['best']!=ranked[i-1]['best'] else summary[-1]['rank']
        item=dict(rank=rank,id=ident,name=r['name'],family=r['family'],best_digits=r['best'],
                  median_digits=r['median'],minimum_digits=r['minimum'],best_digits_per_second=r['best']/10,
                  median_digits_per_second=r['median']/10,winning_trial=runs.index(best)+1,
                  measured_steps=n,estimated_steps=estimate(fit,r['best']),estimate_model=fit['type'],
                  step_definition=e['step'],inner_work=inner_work(e,n),backend=best['backend'],
                  implementation=best['implementation'],strategy=best['strategy'],workers=best['workers'],
                  median_cpu_cores=statistics.median(t['average_cpu_cores'] for t in runs),
                  winning_last_report_ms=best['last_report_ns']/1e6 if best['last_report_ns'] is not None else None,
                  winning_checkpoints=best['checkpoint_count'])
        summary.append(item)
        shown=[]
        for j,t in enumerate(runs,1):
            tr=dict(id=ident,trial=j,status=t['status'],wall_seconds=t['budget_ns']/1e9,
                    correct_digits=t['matching_digits'],digits_per_second=t['matching_digits']/10,
                    measured_steps=t.get('steps'),estimated_steps=estimate(fit,t['matching_digits']),
                    inner_work=inner_work(e,t['steps']) if t.get('steps') is not None else '',
                    last_report_ms=t['last_report_ns']/1e6 if t['last_report_ns'] is not None else None,
                    checkpoint_count=t['checkpoint_count'],requested_dps=t.get('working_dps'),
                    workers=t['workers'],cpu_seconds=t['cpu_seconds'],average_cpu_cores=t['average_cpu_cores'],
                    backend=t['backend'],implementation=t['implementation'],strategy=t['strategy'],
                    kill_requested_ms=t['kill_requested_ns']/1e6,joined_ms=t['joined_ns']/1e6,
                    rejected_late_messages=t['rejected_late_messages'],certificate_sha256=t.get('certificate_sha256'))
            trials.append(tr)
            shown.append(tr)
        browser.append(dict(item,trials=shown,profile=[{k:p[k] for k in ('steps','matching_digits','precision_capped')}
                                                       for p in profiles[ident]],model=fit))
    export(OUT/'Ten_Second_Rankings.csv',summary)
    export(OUT/'Ten_Second_Trials.csv',trials)
    save(OUT/'step_models.json',models)
    save(OUT/'browser_results.json',dict(environment=env,audit=audit,rows=browser))
    save(OUT/'all_results.json',dict(environment=env,audit=audit,rows=ranked))
    return browser,trials

