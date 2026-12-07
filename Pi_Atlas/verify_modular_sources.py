"""Optional symbolic provenance check. Requires SymPy, not needed to run the lab."""
import json
from pathlib import Path
import sympy as s
root=Path(__file__).resolve().parent
data=json.loads((root/'catalogue.json').read_text())
r=s.sqrt(2)
Ns=[7,15,23,35,71]
Ds=[256*(11+8*r)**2,256*9*(5+4*r)**4,256*81*(147+104*r)**2,256*81*49*(8*r+5*s.sqrt(5))**4,256*81*(467539+330600*r)**2]
ls=[(9-3*r)/56,(29-9*r)/280,(175-81*r)/1288,(1543-294*s.sqrt(10))/(8*5*13*31),(1949011-1110429*r)/(8*5*7*23*31*71)]
rows=[]
for i,N in enumerate(Ns,1):
    e=next(e for e in data['entries'] if e['id']==f'PI-HYP-{20+i:03}')
    p={k:s.sympify(v) for k,v in e['params'].items()}
    checks=[s.simplify(p['D']-Ds[i-1])==0,s.simplify(p['A']/p['B']-ls[i-1])==0,s.simplify((p['B']/p['K'])**2-2*N*(1-256/p['D']))==0]
    assert all(checks)
    assert p['B'].is_positive is True and p['K'].is_positive is True
    rows.append(dict(id=e['id'],level=2,N=N,checks=checks,positive_normalization=True,D_table=s.sstr(Ds[i-1]),lambda_table=s.sstr(ls[i-1])))
(root/'results'/'level2_source_equivalence.json').write_text(json.dumps(rows,indent=2))
print('Level-2 formulas: denominator, A/B and positive normalization match Table 7.')
