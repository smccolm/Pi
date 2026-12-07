"""Compile exact rational term recurrences to integer polynomial metadata.
Only authoring needs SymPy. Runtime never invokes symbolic algebra.
"""
import json,math
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];n=s.symbols('n')
data=json.loads((ROOT/'catalogue.json').read_text());plans={}
def coeff(expr):return [str(v) for v in reversed(s.Poly(s.expand(expr),n).all_coeffs())]
def pair(x):
    p,q=s.fraction(s.cancel(x));p=s.Poly(p,n);q=s.Poly(q,n)
    den=s.ilcm(*[s.denom(c) for c in p.all_coeffs()+q.all_coeffs()])
    return coeff(p.as_expr()*den),coeff(q.as_expr()*den)
def put(ident,weight,ratio,**kw):
    a,b=pair(weight);p,q=pair(ratio);plans[ident]=dict(polys=[a,b,p,q],**kw)
for e in data['entries']:
    k=e['kind'];p=e['params'];ident=e['id']
    if k=='factorial_sum':
        start=p['start'];x=n+start;q=s.sympify(p['q']);t0=q**start
        ratio=q
        for a,b,power in p['factors']:
            t0*=s.factorial(a*start+b)**power
            for j in range(1,a+1):ratio*=(a*(x-1)+b+j)**power
        w=sum(s.sympify(c)*x**j for j,c in enumerate(p['poly']))*t0
        for a,b,power in p['den']:w/=(a*x+b)**power
        put(ident,w,ratio,offset=p['offset'],scale=p['scale'],power=p['power'])
    elif k=='hyper' and all(s.sympify(p[v]).is_Rational for v in ['z','A','B']):
        r=[s.sympify(x) for x in p['r']]
        put(ident,s.sympify(p['A'])+s.sympify(p['B'])*n,s.sympify(p['z'])*s.prod(n-1+x for x in r)/n**3,scale=p['K'],power='-1',offset='0',reciprocal_scale=True)
    elif k=='chudnovsky':put(ident,13591409+545140134*n,-24*(6*n-5)*(2*n-1)*(6*n-1)/(n**3*640320**3),scale='426880*sqrt(10005)',power='-1',offset='0',reciprocal_scale=True)
    elif k=='guillera':put(ident,820*n*n+180*n+13,-(2*n-1)**5/(32768*n**5),scale='128',power='-1/2',offset='0',reciprocal_scale=True)
    elif k=='leibniz':put(ident,4/(2*n+1),-1,scale='1',offset='0',power='1')
    elif k=='nilakantha':put(ident,4/((2*n+2)*(2*n+3)*(2*n+4)),-1,scale='1',offset='3',power='1')
    elif k in ['basel','eta']:put(ident,1/(n+1)**2,1 if k=='basel' else -1,scale='6' if k=='basel' else '12',offset='0',power='1/2')
    elif k=='euler':put(ident,2,n/(2*n+1),scale='1',offset='0',power='1')
    elif k=='arcsin':put(ident,3,(2*n-1)**2/(8*n*(2*n+1)),scale='1',offset='0',power='1')
    elif k=='brink':put(ident,5*n+3,n*(2*n-1)*(2*n)/(2*(3*n)*(3*n+1)*(3*n+2)),scale='1',offset='0',power='1')
(ROOT/'performance/plans.json').write_text(json.dumps(plans,indent=2))
print('Exact polynomial plans:',len(plans))
