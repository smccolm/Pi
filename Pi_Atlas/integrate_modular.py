"""Validate and deduplicate a normalized modular corpus before admission."""
from engine import *
import sympy as sp
from collections import Counter

RS={1:['1/6','1/2','5/6'],2:['1/4','1/2','3/4'],3:['1/3','1/2','2/3'],4:['1/2','1/2','1/2']}

def normalized(e):
    p=e['params'];k=e['kind']
    if k=='hyper':return sorted(p['r']),sp.sympify(p['z']),sp.sympify(p['A'])/sp.sympify(p['B'])
    if k=='factorial4':return sorted(RS[2]),256/sp.sympify(p['D']),sp.sympify(p['A'])/sp.sympify(p['B'])
    if k=='chudnovsky':return sorted(RS[1]),-sp.Rational(1728,640320**3),sp.Rational(13591409,545140134)
    if k=='borwein25':
        r=sp.sqrt(61);return sorted(RS[1]),-1728/(5280*(236674+30303*r))**3,(1657145277365+212175710912*r)/(107578229802750+13773980892672*r)
    return None

def main():
    data=json.loads((ROOT/'modular_table_data.json').read_text());existing=[(e['id'],normalized(e)) for e in CATALOGUE['entries'] if normalized(e) and int(e['id'].split('-')[-1])<=25]
    prior=json.loads((ROOT/'modular_additions.json').read_text()) if (ROOT/'modular_additions.json').exists() else []
    # Table 11 contains both signs, sometimes at the same nu. Include the sign.
    stable={(r['table'],r['nu'],r['name'].endswith('positive')):r['id'] for r in prior}
    # Existing measurements provide a second persisted identity-name mapping.
    import re
    measured=ROOT/'results'/'all_profiles.json'
    if measured.exists():
        for row in json.loads(measured.read_text())['rows']:
            match=re.fullmatch(r'Ramanujan-type level (\d), nu=([^,]+), (positive|alternating)',row.get('name',''))
            if match and int(row['id'].split('-')[-1])>=26:
                level,nu,sign=match.groups();level=int(level)
                table=11 if level==4 else {1:5,2:7,3:9}[level]+(sign=='alternating')
                stable[(table,nu,sign=='positive')]=row['id']
    additions=[];nextid=max([25]+[int(r['id'].split('-')[-1]) for r in prior])+1;ctx=context(180)
    for r in data['rows']:
        if r['status']!='candidate':continue
        level=r['level'];z=sp.sympify(r['z']);lam=sp.sympify(r['lambda_value']);rs=sorted(RS[level]);match=None
        for ident,tup in existing:
            if rs==tup[0] and abs(complex(sp.N(z-tup[1],20)))<1e-18 and abs(complex(sp.N(lam-tup[2],20)))<1e-18:
                if sp.simplify(z-tup[1])==0 and sp.simplify(lam-tup[2])==0:match=ident;break
        if match:r['status']='merged: same normalized series';r['catalogue_id']=match;continue
        old_ident=stable.get((r['table'],r['nu'],r['ratio']>0))
        ident=old_ident or f'PI-HYP-{nextid:03}'
        e=dict(id=ident,name=f"Ramanujan-type level {level}, nu={r['nu']}, {'positive' if r['ratio']>0 else 'alternating'}",kind='hyper',family='HYP',params=dict(r=RS[level],A=r['lambda_value'],B='1',z=r['z'],K=r['K']))
        ENTRIES[ident]=e
        slope=-math.log10(abs(r['ratio'])) if abs(r['ratio'])<1 else 0
        n=min(10000,math.ceil(135/slope)+8) if slope>1e-9 else 2000
        try:
            result=run_one(ident,n,175,seconds=20)
            if slope>1e-9 and result['matching_digits']<110:
                r['status']='excluded: source expression fails numerical normalization';r['observed_matching_digits']=result['matching_digits'];r['observed_value']=result['value'][:45];del ENTRIES[ident];continue
            r['status']='admitted';r['catalogue_id']=ident;r['validation_steps']=n;r['validation_matching_digits']=result['matching_digits']
            additions.append(dict(**e,table=r['table'],nu=r['nu'],source_X_latex=r['source_X_latex'],source_lambda_latex=r['source_lambda_latex'],asymptotic_digits_per_step=slope))
            existing.append((ident,(rs,z,lam)))
            if not old_ident:nextid+=1
        except Exception as exc:r['status']='excluded: computation issue';r['detail']=str(exc)
        (ROOT/'results'/'modular_coverage_audit.json').write_text(json.dumps(data,indent=2))
    (ROOT/'modular_additions.json').write_text(json.dumps(additions,indent=2))
    (ROOT/'results'/'modular_coverage_audit.json').write_text(json.dumps(data,indent=2))
    print(len(additions),'additional modular records',Counter(r['status'] for r in data['rows']))
    for r in data['rows']:
        if 'fails' in r['status'] or 'issue' in r['status'] or 'parse' in r['status']:print(r)
if __name__=='__main__':main()
