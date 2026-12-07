"""Supplemental measurements and final process-backend comparison."""
from measure import save
from engine import *

def main():
    additions=['PI-HYP-020','PI-ARC-013']
    for filename in ['benchmark_100.json','benchmark_large.json','all_profiles.json']:
        rows=json.loads((ROOT/'results'/filename).read_text())['rows']
        rows=[r for r in rows if r['id'] not in additions]
        for ident in additions:
            if filename=='benchmark_100.json':rows.append(target_run(ident,100,seconds=2))
            elif filename=='benchmark_large.json':
                for d in [1000,10000]:rows.append(target_run(ident,d,seconds=12))
            else:
                for n in range(1,9):rows.append(run_one(ident,n,recommended_precision(ident,n)))
        save(filename,rows)
    rows=[]
    for digits in [1000,10000,19000]:
        for backend in ['recurrence','binary','parallel']:
            r=target_run('PI-HYP-018',digits,backend,2,seconds=20,repeats=3)
            rows.append(r);save('parallel_comparison.json',rows,process_start_method='spawn');print(digits,backend,r.get('median_compute_seconds'),flush=True)

if __name__=='__main__':main()
