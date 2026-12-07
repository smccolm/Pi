"""Extended-budget measurements for the costly radical presets."""
from measure import save
from engine import *

def main():
    rows=json.loads((ROOT/'results'/'benchmark_large.json').read_text())['rows']
    for ident in ['PI-ARC-010','PI-CMP-001','PI-CMP-002']:
        r=target_run(ident,10000,seconds=120,repeats=3)
        rows=[x for x in rows if not (x['id']==ident and x['target_digits']==10000)]
        r['budget_seconds']=120
        rows.append(r)
        save('benchmark_large.json',rows)
        print(ident,r['status'],r.get('median_compute_seconds'),flush=True)
if __name__=='__main__':main()
