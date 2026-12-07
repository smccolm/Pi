"""Check published finite truncations of each streaming implementation against the original engine."""
import json
import sys
from pathlib import Path
from flint import arb,ctx
import streams
import gpu
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import engine

def main():
    source=json.loads((ROOT/'performance/local_results/all_results.json').read_bytes())
    validated=[]
    if source['environment']['gpu']:
        gpu.initialize();streams.initialize_gpu_range()
    for r in source['rows']:
        ident=r['id']; e=streams.fast.ENTRIES[ident]
        options={r['selected']['backend']}
        options.update(v['candidate']['backend'] for v in r['variants'] if 'candidate' in v)
        for backend in options:
            plan=dict(backend=backend,working_dps=120,steps=48,work=90,workers=1)
            if not streams.can_stream(e,plan):continue
            gen=streams.checkpoints(ident,plan,'stream')
            tests=[]
            for _ in range(4):
                val,n,d,w=next(gen)
                if n>700:break
                ref,_=engine.compute(ident,n,160,seconds=30)
                with ctx.workdps(115):
                    diff=abs(val-arb(engine.context(170).nstr(ref,160)))
                    tolerance=arb('1e-12' if backend=='cuda' else ('1e-75' if len(tests)==0 else '1e-90'))
                    if not diff<tolerance:raise AssertionError((ident,backend,n,str(diff)))
                tests.append(n)
            validated.append(dict(id=ident,backend=backend,steps=tests))
    path=ROOT/'performance/stream_validation.json'
    path.write_text(json.dumps(validated,indent=2),encoding='utf8')
    print('Validated',len(validated),'formula/backend streaming pairs.')

if __name__=='__main__':main()
