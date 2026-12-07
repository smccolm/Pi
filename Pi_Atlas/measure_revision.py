"""Extend saved measurements without relabelling earlier runs as new timings."""
from engine import *

def main():
    for filename,mode in [('all_profiles.json','profile'),('benchmark_100.json','target')]:
        path=ROOT/'results'/filename;data=json.loads(path.read_text());rows=data['rows']
        for r in rows:
            r['name']=ENTRIES[r['id']]['name'];r.setdefault('research_date','2026-12-04')
        known={r['id'] for r in rows}
        for ident in ENTRIES:
            if ident in known:continue
            if mode=='profile':new=[run_one(ident,n,recommended_precision(ident,n),seconds=30) for n in range(1,9)]
            else:new=[target_run(ident,100,seconds=1.5,repeats=3)]
            for r in new:r['research_date']='2026-12-05'
            rows.extend(new);data['rows']=rows;data['revision_environment']=environment()
            data['revision_research_date']='2026-12-05';path.write_text(json.dumps(data,indent=2))
            print(mode,ident,flush=True)
    path=ROOT/'results'/'benchmark_expansion.json';rows=json.loads(path.read_text())['rows'] if path.exists() else []
    for digits in [1000,10000]:
        for ident in ['PI-ITR-005','PI-HYP-064','PI-BIN-023','PI-SAT-001','PI-SAT-003','PI-CLS-008']:
            if any(r['id']==ident and r['target_digits']==digits for r in rows):continue
            r=target_run(ident,digits,seconds=12,repeats=3);r['research_date']='2026-12-05';rows.append(r)
            path.write_text(json.dumps(dict(rows=rows,environment=environment()),indent=2))
            print('large',digits,ident,r['status'],flush=True)
    # Refresh all remaining names after catalogue maintenance.
    for path in (ROOT/'results').glob('*.json'):
        data=json.loads(path.read_text())
        if isinstance(data,dict) and isinstance(data.get('rows'),list):
            for r in data['rows']:
                if r.get('id') in ENTRIES and 'name' in r:r['name']=ENTRIES[r['id']]['name']
            path.write_text(json.dumps(data,indent=2))

if __name__=='__main__':main()
