"""Compare every native implementation to the independent direct implementation."""
import sys,json,math,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import engine
import fast_engine as fast
from flint import arb,ctx
import native,loops

def run():
    native.self_check();loops.warm(fast.CPUS);errors=[];rows=[]
    for ident,e in fast.ENTRIES.items():
        print('Checking',ident,flush=True)
        n=5 if e['kind'] not in ['nested','growing','halfangle'] else 2
        try:
            a,label=fast.evaluate(ident,n,100,min(4,fast.CPUS))
            b,_=engine.compute(ident,n,100,seconds=30)
            with ctx.workdps(90):
                diff=abs(a-arb(engine.context(110).nstr(b,105)))
                tol=arb('1e-12' if e['kind'].startswith('integral_') or e['kind']=='wallis' else '1e-80')
                ok=diff<tol
            rows.append(dict(id=ident,ok=bool(ok),backend=label,steps=n))
            if not ok:errors.append((ident,str(diff)))
        except Exception as ex:errors.append((ident,repr(ex)))
    out=dict(entries=len(rows),failures=errors,rows=rows)
    (Path(__file__).parent/'validation.json').write_text(json.dumps(out,indent=2))
    print('Compared:',len(rows),'Failures:',errors,flush=True)
    if errors:raise SystemExit(1)
if __name__=='__main__':
    try:run()
    finally:fast.close()
