"""Independent truncation models. N on the worker's last packet is the measured step count."""
import math
import sys
from pathlib import Path

from flint import arb,ctx

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import engine

ROOT_ORDERS={'agm':2,'cubic':3,'quartic':4,'nonic':9}
SLOW={'leibniz','nilakantha','basel','eta','wallis','brouncker','madhava_correction','saha'}


def reference_error(entry,n):
    ident=entry['id']
    slow=entry['kind'] in SLOW or entry['kind'].startswith('integral_') or ident in ('PI-BIN-002','PI-HYP-141','PI-ARC-015')
    digits=120 if slow else min(5000,engine.recommended_precision(ident,n))
    value,_=engine.compute(ident,n,digits,seconds=60)
    with ctx.workdps(digits+20):
        error=abs(arb(engine.context(digits+10).nstr(value,digits))-arb.pi())
        return float(-error.log()/arb(10).log())


def model(entry,profile):
    kind=entry['kind']
    if kind=='growing':
        return dict(type='growing depth',offset=entry['params']['offset'])
    if kind in ROOT_ORDERS:
        n=2
        return dict(type='iteration order',order=ROOT_ORDERS[kind],anchor_n=n,anchor_digits=reference_error(entry,n))
    if kind in SLOW or kind.startswith('integral_') or entry['id'] in ('PI-BIN-002','PI-HYP-141','PI-ARC-015'):
        # The fit uses independent direct finite values, including for binary64 contestants.
        samples=[dict(n=n,absolute_digits=reference_error(entry,n)) for n in (32,128,512)]
        a,b=samples[-2:]
        order=(b['absolute_digits']-a['absolute_digits'])/math.log10(b['n']/a['n'])
        if order<=0:
            raise ValueError('Cannot fit power-law convergence for '+entry['id'])
        return dict(type='power law',order=order,anchor_n=b['n'],anchor_digits=b['absolute_digits'],samples=samples)
    rate=entry.get('asymptotic_digits_per_step')
    if rate and rate>0:
        uncapped=[p for p in profile if not p['precision_capped']]
        anchor=uncapped[-1] if uncapped else None
        return dict(type='geometric',digits_per_step=rate,anchor_n=anchor['steps'] if anchor else 0,
                    anchor_digits=anchor['accuracy_score'] if anchor else 0)
    a,b=24,96
    da,db=reference_error(entry,a),reference_error(entry,b)
    rate=(db-da)/(b-a)
    if rate<=0:
        raise ValueError('Cannot fit geometric convergence for '+entry['id'])
    return dict(type='geometric fit',digits_per_step=rate,anchor_n=b,anchor_digits=db)


def estimate(m,d):
    if d<=0:return 0
    if m['type']=='growing depth':
        # Invert D ~ log10(4) N(N+c); the rationalized root avoids cancellation.
        x=d/math.log10(4)
        n=2*x/(m['offset']+math.sqrt(m['offset']**2+4*x))
    elif m['type']=='iteration order':
        n=m['anchor_n']+math.log(d/m['anchor_digits'],m['order'])
    elif m['type']=='power law':
        n=m['anchor_n']*10**((d-m['anchor_digits'])/m['order'])
    else:
        n=m['anchor_n']+(d-m['anchor_digits'])/m['digits_per_step']
    return max(1,math.ceil(n))


def inner_work(entry,n):
    kind,p=entry['kind'],entry['params']
    if kind=='machin':
        return f"{len(p['angles'])} angle series, {n*len(p['angles']):,} Taylor terms in total"
    if kind in ('nested','growing'):
        depth=n+p['offset'] if kind=='growing' else p['depth']-1
        return f"{depth:,} radical updates and two {n:,}-term series"
    if kind in ('halfangle','halfangle_asin'):
        return f"{p['depth']:,} radical updates and {n:,} series terms"
    if kind=='madhava_correction':
        return f"{n:,} Leibniz terms and a rational correction of order {p['order']}"
    if kind=='saha':
        return f"{n:,} corrections at parameter λ = {p['lambda']}"
    if kind in ('integral_atan','integral_log','integral_dalzell'):
        return f"{n:,} Simpson panels over {2*n:,} subintervals"
    if kind.startswith('integral_'):
        return f"{n:,} midpoint samples"
    if kind in ('bbp','bellard','base4','rational_blocks','euler_machin'):
        count={'bbp':4,'bellard':7,'base4':3,'euler_machin':2}.get(kind,len(p.get('block',[])))
        return f"{n:,} blocks with {count} components per block"
    if kind in ('sato7','sun_w','trinomial'):
        return f"{n:,} outer terms including coefficient construction"
    return entry['step']

