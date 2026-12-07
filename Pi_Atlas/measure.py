"""Reproducible measurements; writes intermediate results after every formula."""
import json
from pathlib import Path
from datetime import datetime,timezone
from engine import *

def save(name,rows,**extra):
    obj=dict(environment=environment(),recorded_utc=datetime.now(timezone.utc).isoformat(),rows=rows,**extra)
    (ROOT/'results'/name).write_text(json.dumps(obj,indent=2),encoding='utf-8')

def main():
    rows=[]
    for ident in ENTRIES:
        r=target_run(ident,100,seconds=1.5,repeats=3)
        rows.append(r);save('benchmark_100.json',rows);print('TARGET100',ident,r['status'],r.get('median_compute_seconds'),flush=True)
    selected=['PI-ARC-002','PI-ARC-005','PI-ARC-009','PI-ARC-010','PI-HYP-017','PI-HYP-018','PI-HYP-019','PI-HYP-021','PI-HYP-022','PI-HYP-023','PI-HYP-024','PI-HYP-025','PI-DIG-001','PI-DIG-002','PI-ITR-002','PI-ITR-003','PI-ITR-004','PI-CMP-001','PI-CMP-002']
    rows=[]
    for digits in [1000,10000]:
        for ident in selected:
            r=target_run(ident,digits,seconds=12,repeats=3)
            rows.append(r);save('benchmark_large.json',rows);print('TARGET',digits,ident,r['status'],r.get('median_compute_seconds'),flush=True)
    rows=[]
    for digits in [1000,10000,19000]:
        for backend in ['recurrence','binary','parallel']:
            r=target_run('PI-HYP-018',digits,backend,2,seconds=20,repeats=3)
            rows.append(r);save('parallel_comparison.json',rows);print('BACKEND',digits,backend,r.get('median_compute_seconds'),flush=True)
    rows=[]
    for ident in ENTRIES:
        for n in range(1,9):
            precision=recommended_precision(ident,n)
            r=run_one(ident,n,precision,seconds=25);rows.append(r)
        save('all_profiles.json',rows)
        print('PROFILE',ident,flush=True)
    example_ids=['PI-HYP-017','PI-HYP-018','PI-HYP-019','PI-HYP-025','PI-CMP-002','PI-ITR-004']
    save('sample_profiles.json',[r for r in rows if r['id'] in example_ids])
    save('level2_profiles.json',[r for r in rows if r['id'] in [f'PI-HYP-{i:03}' for i in range(21,26)]])
    print('Measurements complete.',flush=True)

if __name__=='__main__':main()
