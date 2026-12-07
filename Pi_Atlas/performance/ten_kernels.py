"""Finite approximations for the ten-second desktop study. No reference constants here."""
import math
import time
from fractions import Fraction

import gmpy2 as g
from flint import arb, ctx, fmpz
import benchmark
import fast_engine as fast
import native
import streams

ANGLES = {'machin', 'madhava'}
DIGITAL = {'bbp', 'bellard', 'base4', 'rational_blocks'}
ROOT_ITERATIONS = {'agm', 'quartic', 'cubic', 'nonic'}
GUARD_DPS = 160_000_000


def rational_plan(e):
    """Each block is c*q^j/(a*j+b)^p; q and all coefficients are exact."""
    kind, p = e['kind'], e['params']
    if kind == 'machin':
        return [(Fraction(-1, q*q), c, 2, 1, 1, q) for c, q in p['angles']], arb(1), '1'
    if kind == 'madhava':
        return [(Fraction(-1, 3), 1, 2, 1, 1, 1)], 2*arb(3).sqrt(), '1'
    if kind == 'bbp':
        p = dict(q='1/16', block=[[4,8,1,1],[-2,8,4,1],[-1,8,5,1],[-1,8,6,1]], scale='1', power='1')
    elif kind == 'base4':
        p = dict(q='-1/4', block=[[2,4,1,1],[2,4,2,1],[1,4,3,1]], scale='1', power='1')
    elif kind == 'bellard':
        p = dict(q='-1/1024', block=[[-32,4,1,1],[-1,4,3,1],[256,10,1,1],[-64,10,3,1],[-4,10,5,1],[-4,10,7,1],[1,10,9,1]], scale='1/64', power='1')
    return [(Fraction(p['q']), c, a, b, power, 1) for c,a,b,power in p['block']], fast.number(p['scale']), p['power']


def rational_sum(e, n, workers):
    components, scale, exponent = rational_plan(e)
    bits = ctx.prec
    def one(q, c, a, b, p, denominator):
        poly = [math.comb(p, j)*b**(p-j)*a**j for j in range(p+1)]
        return native.sum_poly([[c], poly, [q.numerator], [q.denominator]], n, bits)/denominator
    terms = fast.tasks([lambda term=term: one(*term) for term in components], workers)
    return fast.power(scale*sum(terms), exponent)


def saha_checkpoints(plan):
    lam = fast.number(3)
    dps = 160
    ctx.dps = dps+30
    total, inverse_factorial = arb(4), arb(1)
    n = 0
    block = max(2, plan['target']//80)
    while True:
        for j in range(n+1, n+block+1):
            inverse_factorial /= j
            coefficient = arb((2*j+1)**2)/(4*(j+lam))-j
            total += (1/(j+lam)-arb(4)/(2*j+1))*coefficient.rising(j-1)*inverse_factorial
        n += block
        yield total,n,dps,n


def recurrence(ident, dps):
    """Publish each completed root iteration with its actual update count."""
    kind = fast.ENTRIES[ident]['kind']
    ctx.dps = dps+35
    with g.context(precision=ctx.prec):
        one=g.mpfr(1)
        if kind=='agm':
            a,b,t,power = one,one/g.sqrt(2),one/4,1
        elif kind=='quartic':
            y=g.sqrt(2)-1
            a,power=6-4*g.sqrt(2),8
        else:
            a=one/3
            r=(g.sqrt(3)-1)/2
            s=r if kind=='cubic' else g.rootn(1-r**3,3)
        for n in range(1, 100):
            if kind=='agm':
                midpoint=(a+b)/2
                b=g.sqrt(a*b)
                difference=a-midpoint
                t-=power*difference**2
                a=midpoint
                power*=2
                value=(a+b)**2/(4*t)
                done=abs(difference)<g.exp2(-ctx.prec//2)
            elif kind=='quartic':
                y4=y**4
                u=g.sqrt(g.sqrt(1-y4))
                y=y4/((1+u)**2*(1+u*u))
                a=a*(1+y)**4-power*y*(1+y+y*y)
                power*=4
                value=1/a
                done=abs(y)<g.exp2(-ctx.prec)
            elif kind=='cubic':
                r=3/(1+2*g.rootn(1-s**3,3))
                s=(r-1)/2
                a=r*r*a-g.mpfr(3)**(n-1)*(r*r-1)
                value=1/a
                done=not s
            else:
                t=1+2*r
                u=g.rootn(9*r*(1+r+r*r),3)
                v=t*t+t*u+u*u
                w=27*(1+s+s*s)/v
                a=w*a+g.mpfr(3)**(2*n-3)*(1-w)
                s=(1-r)**3/((t+2*u)*v)
                r=g.rootn(1-s**3,3)
                value=1/a
                done=not s
            yield fast.to_arb(value),n,dps,dps
            if done:
                return


def finite(ident, work, plan):
    n,d=benchmark.settings(ident,work,plan['backend'])
    if d>GUARD_DPS or n>2**56:
        raise ArithmeticError('Numerical resource limit exceeded')
    ctx.dps=d+30
    ctx.threads=plan['workers']
    if plan['kernel']=='rational':
        value=rational_sum(fast.ENTRIES[ident],n,plan['workers'])
    else:
        value,_=fast.evaluate(ident,n,d,plan['workers'],plan['backend'])
    return value,n,d,work


def checkpoints(ident, plan, mode):
    streams.MAX_DPS=GUARD_DPS
    e=fast.ENTRIES[ident]
    kind=e['kind']
    target=plan['target']
    # Initialization of every formula and every finite prefix starts inside the window.
    seed, _=fast.evaluate(ident,2,80,1,plan['backend'])
    yield seed,2,80,2
    ctx.threads=plan['workers']
    if plan['kernel']=='saha':
        yield from saha_checkpoints(plan)
    elif kind in ROOT_ITERATIONS:
        goal=max(120,int(target*plan['first']))
        while True:
            yield from recurrence(ident,goal)
            goal=max(goal+40,int(goal*1.7))
    elif mode=='stream':
        steps,d=benchmark.settings(ident,target,plan['backend'])
        settings=dict(plan,steps=steps,work=target,working_dps=d)
        if kind in ('viete','archimedes'):
            yield from streams.iterate(ident,settings)
        elif plan['backend']=='cuda':
            yield from streams.gpu_blocks(ident,settings)
        elif kind=='madhava_correction':
            yield from streams.corrected_blocks(ident,settings)
        elif kind=='sato7':
            yield from streams.sato_stream(settings)
        elif kind in ANGLES | DIGITAL:
            yield from streams.rational_stream(ident,settings)
        else:
            yield from streams.hyper_blocks(ident,settings)
    else:
        # Time a genuine intermediate approximation. Its observed arithmetic and
        # publication cost predicts a larger finite truncation in this same trial.
        start=time.perf_counter()
        work=max(8,int(target*plan['first']))
        yield finite(ident,work,plan)
        elapsed=max(.001,time.perf_counter()-start)
        remaining=max(.02,9.65-elapsed)
        scale=(remaining/elapsed)**plan['elasticity']
        work=max(work+1,min(int(work*scale),int(target*1.6)))
        while True:
            yield finite(ident,work,plan)
            work=max(work+1,int(work*1.14))

