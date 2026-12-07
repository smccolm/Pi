"""Check finite approximations, branch choices for new identities, and exact digit counting."""
from fractions import Fraction
import json
from pathlib import Path
import sys
import time

import gmpy2 as g
from flint import arb, ctx
import ten_kernels as k
import ten_verify
from ten_study import HERE, OUT, save
sys.path.insert(0,str(HERE.parent))
import engine


def prove_angles(angles):
    # The product's phase is sum (c/4)*atan(1/q), including negative angles by conjugation.
    x,y=1,0
    lo,hi=Fraction(0),Fraction(0)
    for c,q in angles:
        m=c//4
        assert m*4==c
        for _ in range(abs(m)):
            sign=1 if m>0 else -1
            x,y=q*x-sign*y,sign*x+q*y
        z=Fraction(1,q)
        ends=[m*z,m*(z-z**3/3)]
        lo+=min(ends)
        hi+=max(ends)
    assert x==y and x>0 and lo>0 and hi<1
    return dict(real_equals_imaginary=True,angle_lower=str(lo),angle_upper=str(hi))


def main():
    OUT.mkdir(exist_ok=True)
    direct=[]
    profile=[]
    proofs={}
    for ident,e in k.fast.ENTRIES.items():
        steps=5
        val,_=k.fast.evaluate(ident,steps,120,4)
        ref,_=engine.compute(ident,steps,140,seconds=40)
        with ctx.workdps(120):
            expected=arb(engine.context(150).nstr(ref,140))
            tol=arb('1e-12' if e['kind']=='wallis' else '1e-85')
            assert abs(val-expected)<tol,ident
            if e['kind'] in k.ANGLES|k.DIGITAL:
                for n in (5,32):
                    val=k.rational_sum(e,n,4)
                    ref,_=engine.compute(ident,n,140,seconds=40)
                    assert abs(val-arb(engine.context(150).nstr(ref,140)))<tol,(ident,n)
            if e['kind'] in k.ROOT_ITERATIONS:
                gen=k.recurrence(ident,120)
                for value,n,_,_ in gen:
                    ref,_=engine.compute(ident,n,140,seconds=40)
                    assert abs(value-arb(engine.context(150).nstr(ref,140)))<tol,(ident,n)
                    if n==4:break
            if e['kind']=='saha':
                gen=k.saha_checkpoints(dict(target=160))
                for _ in range(3):
                    value,n,_,_=next(gen)
                    ref,_=engine.compute(ident,n,140,seconds=40)
                    assert abs(value-arb(engine.context(150).nstr(ref,140)))<tol,(ident,n)
        direct.append(ident)
        if ident in ('PI-ARC-016','PI-ARC-017','PI-ARC-018'):
            proofs[ident]=prove_angles(e['params']['angles'])
            for n in range(1,9):
                row=engine.run_one(ident,n,engine.recommended_precision(ident,n),seconds=20)
                profile.append(row)
    matched=[]
    for ident in ('PI-ARC-001','PI-ARC-002','PI-ARC-016','PI-DIG-001','PI-DIG-004'):
        e=k.fast.ENTRIES[ident]
        for n in (2048,16384):
            d=int(n*(e.get('asymptotic_digits_per_step') or 1.2))+80
            ctx.dps=d+30
            start=time.perf_counter()
            a,_=k.fast.evaluate(ident,n,d,4)
            normal=time.perf_counter()-start
            start=time.perf_counter()
            b=k.rational_sum(e,n,4)
            exact=time.perf_counter()-start
            assert a.overlaps(b),(ident,n)
            matched.append(dict(id=ident,steps=n,working_digits=d,general_seconds=normal,rational_seconds=exact))
    save(OUT/'preflight.json',dict(validated_formula_ids=direct,exact_angle_proofs=proofs,matched_work=matched))
    save(OUT/'additional_profiles.json',dict(rows=profile))
    print(f'Finite kernels checked for {len(direct)} entries; {len(proofs)} exact angle proofs; {len(matched)} fixed-work comparisons.')


if __name__=='__main__':
    main()

