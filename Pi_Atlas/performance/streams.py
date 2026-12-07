"""Progressively publish finite formula evaluations. All numerical state starts inside the clock."""
import math
from fractions import Fraction
from time import perf_counter

import flint
import gmpy2 as g
from flint import arb, ctx

import fast_engine as fast
import native
from benchmark import settings

ITERATIVE={'agm','cubic','quartic','nonic','viete','archimedes'}
SUMS={'leibniz','nilakantha','basel','eta','wallis'}
MAX_DPS=10_000_000

def as_arb(z):
    return arb(flint.fmpz(int(z)))

def can_stream(e, plan):
    if e['kind'] in ITERATIVE:return True
    if plan['backend']=='cuda' and e['kind'] in SUMS:return True
    if plan['backend']=='native' and e['kind'] in ('madhava_correction','machin','madhava','bbp','bellard','base4','rational_blocks','sato7'):return True
    return e['kind'] in ('hyper','factorial4','chudnovsky','borwein25') and plan['steps']<2_000_000 and plan['backend']=='native'

def batch(ident, plan, mode):
    """Geometric refinements let opaque finite-product and quadrature kernels publish at increasing precision."""
    target=plan['work']
    first=0.055 if mode=='batch' else 0.21
    second=0.93 if mode=='batch' else 0.72
    last=0
    for factor in (first,second):
        work=max(last+1,int(target*factor))
        n,d=settings(ident,work,plan['backend'])
        value,_=fast.evaluate(ident,n,d,plan['workers'],plan['backend'])
        yield value,n,d,work
        last=work
    while True:
        last=max(last+1,int(last*1.30))
        n,d=settings(ident,last,plan['backend'])
        if d>MAX_DPS or n>2**50:raise MemoryError('Work guard reached')
        value,_=fast.evaluate(ident,n,d,plan['workers'],plan['backend'])
        yield value,n,d,last

def hyper_parameters(e):
    p=e['params'];kind=e['kind']
    if kind=='chudnovsky':
        return 6,-arb(1728)/640320**3,arb(13591409),arb(545140134),426880*arb(10005).sqrt()
    if kind=='factorial4':
        return 4,256/fast.number(p['D']),fast.number(p['A']),fast.number(p['B']),fast.number(p['K'])
    if kind=='borwein25':
        t=arb(61).sqrt();c=(5280*(236674+30303*t))**3
        return 6,-1728/c,1657145277365+212175710912*t,107578229802750+13773980892672*t,c.sqrt()/12
    r=tuple(Fraction(x) for x in p['r'])
    level=next(d for d in (2,3,4,6) if Fraction(1,d) in r and (d!=2 or len(set(r))==1))
    return level,fast.number(p['z']),fast.number(p['A']),fast.number(p['B']),fast.number(p['K'])

def coefficient(level,n):
    c=g.comb(2*n,n)
    if level==2:return c**3
    if level==3:return c*c*g.comb(3*n,n)
    if level==4:return c*c*g.comb(4*n,2*n)
    return c*g.comb(3*n,n)*g.comb(6*n,3*n)

def shift(poly,offset):
    coeff=list(map(int,poly))
    return [sum(coeff[i]*math.comb(i,j)*offset**(i-j) for i in range(j,len(coeff))) for j in range(len(coeff))]

def hyper_blocks(ident,plan):
    e=fast.ENTRIES[ident];target=plan['steps']
    d=min(MAX_DPS,max(100,int(plan['working_dps']*1.5)))
    ctx.dps=d+30;ctx.threads=plan['workers']
    level,z,a,b,scale=hyper_parameters(e)
    base=z/{2:64,3:108,4:256,6:1728}[level]
    pars=[Fraction(1,level),Fraction(1,2),1-Fraction(1,level)]
    polynomial=fast.PLANS.get(ident)
    n=0;total=arb(0);block=max(2,target//8)
    while True:
        # The prefix already in total is preserved. Each new block starts at its exact binomial coefficient.
        factor=as_arb(coefficient(level,n))*base**n if n else arb(1)
        # Later blocks only need precision for the portion of the sum they can still change.
        decay=max(0,n*max(0,e.get('asymptotic_digits_per_step') or 0))
        local=max(64,d-int(decay)+40)
        with ctx.workdps(local):
            if polynomial:
                shifted=[shift(p,n) for p in polynomial['polys']]
                part=native.sum_poly(shifted,block,ctx.prec)
            else:
                r=[u+n for u in pars];den=[n+1]*3
                rr=[r[0]+1,*r[1:]]
                bits=ctx.prec
                sums=fast.tasks([lambda:native.sum_fmpq(r,den,z,block,bits),
                                 lambda:native.sum_fmpq(rr,den,z,block,bits)],plan['workers'])
                u=arb(str(pars[0]))
                part=(a-b*u)*sums[0]+b*(u+n)*sums[1]
        total+=factor*part;n+=block
        yield scale/total,n,d,n
        if n>target*1.5:
            # The fixed-precision accumulator has reached its useful range. Restart at higher precision.
            break
    larger=dict(plan,steps=n*2,working_dps=min(MAX_DPS,d*2))
    yield from hyper_blocks(ident,larger)

def iterate(ident,plan):
    kind=fast.ENTRIES[ident]['kind'];goal=max(160,int(plan['working_dps']*1.22))
    while True:
        ctx.dps=min(goal,MAX_DPS)+30
        with g.context(precision=ctx.prec):
            one=g.mpfr(1);sqrt=g.sqrt
            a=one;b=one/sqrt(2);t=one/4;pw=1
            y=sqrt(2)-1
            if kind=='quartic':a=6-4*sqrt(2);pw=8
            if kind in ('cubic','nonic'):a=one/3;r=(sqrt(3)-1)/2;s=r if kind=='cubic' else g.rootn(1-r**3,3)
            u=2*sqrt(3);lo=g.mpfr(3);rad=g.mpfr(0);prod=one
            n=0;next_report=perf_counter()
            while True:
                done=False
                if kind=='agm':
                    aa=(a+b)/2;b=sqrt(a*b);c=a-aa;t-=pw*c*c;a=aa;pw*=2
                    done=abs(c)<g.exp2(-ctx.prec//2)
                elif kind=='quartic':
                    u=sqrt(sqrt(1-y**4));y=y**4/((1+u)**2*(1+u*u))
                    a=a*(1+y)**4-pw*y*(1+y+y*y);pw*=4;done=abs(y)<g.exp2(-ctx.prec)
                elif kind=='cubic':
                    r=3/(1+2*g.rootn(1-s**3,3));s=(r-1)/2;a=r*r*a-g.mpfr(3)**n*(r*r-1);done=not s
                elif kind=='nonic':
                    t=1+2*r;u=g.rootn(9*r*(1+r+r*r),3);v=t*t+t*u+u*u;w=27*(1+s+s*s)/v
                    a=w*a+g.mpfr(3)**(2*n-1)*(1-w);s=(1-r)**3/((t+2*u)*v);r=g.rootn(1-s**3,3);done=not r
                elif kind=='archimedes':
                    u=2*u*lo/(u+lo);lo=sqrt(u*lo);done=u==lo
                else:
                    rad=sqrt(2+rad);prod*=rad/2;done=rad==2
                n+=1
                if kind not in ('archimedes','viete') or perf_counter()>=next_report or done:
                    if kind=='agm':v=(a+b)**2/(4*t)
                    elif kind=='archimedes':v=(u+lo)/2
                    elif kind=='viete':v=2/prod
                    else:v=1/a
                    yield fast.to_arb(v),n,goal,n
                    next_report=perf_counter()+.025
                if done:break
        goal*=2
        if goal>MAX_DPS:raise MemoryError('Work guard reached')

def corrected_blocks(ident,plan):
    order=fast.ENTRIES[ident]['params']['order'];ctx.dps=plan['working_dps']+40
    ctx.threads=plan['workers'];n=0;total=arb(0);block=max(1,plan['steps']//30)
    while True:
        total+=(-1)**n*native.sum_poly([[1],[2*n+1,2],[-1],[1]],block,ctx.prec)
        n+=block;tail=arb(4*n)
        for j in range(order-1,0,-1):tail=4*n+4*j*j/tail
        yield 4*(total+(-1)**n/tail),n,ctx.dps-30,n

def rational_stream(ident,plan):
    e=fast.ENTRIES[ident];k=e['kind'];p=e['params']
    d=max(100,int(plan['working_dps']*1.55));ctx.dps=d+30;ctx.threads=plan['workers']
    if k=='machin':
        terms=[(arb(c)/q,2,1,1,-arb(1)/q**2) for c,q in p['angles']];scale=arb(1);power='1'
    elif k=='madhava':
        terms=[(2*arb(3).sqrt(),2,1,1,-arb(1)/3)];scale=arb(1);power='1'
    else:
        if k=='bbp':p=dict(q='1/16',block=[[4,8,1,1],[-2,8,4,1],[-1,8,5,1],[-1,8,6,1]],scale='1',power='1')
        if k=='base4':p=dict(q='-1/4',block=[[2,4,1,1],[2,4,2,1],[1,4,3,1]],scale='1',power='1')
        if k=='bellard':p=dict(q='-1/1024',block=[[-32,4,1,1],[-1,4,3,1],[256,10,1,1],[-64,10,3,1],[-4,10,5,1],[-4,10,7,1],[1,10,9,1]],scale='1/64',power='1')
        z=fast.number(p['q']);terms=[(arb(c),a,b,k,z) for c,a,b,k in p['block']]
        scale=fast.number(p['scale']);power=p['power']
    n=0;total=arb(0);size=max(1,plan['steps']//10)
    while True:
        def block(c,a,b,k,z):
            r=Fraction(b,a)+n
            return c*z**n/((a*n+b)**k)*native.sum_fmpq([r]*k,[r+1]*k,z,size,ctx.prec)
        total+=sum(fast.tasks([lambda term=term:block(*term) for term in terms],plan['workers']))
        n+=size
        yield fast.power(scale*total,power),n,d,n
        if n>1.55*plan['steps']:break
    yield from rational_stream(ident,dict(plan,working_dps=d*2,steps=n*2))

def sato_stream(plan):
    d=max(100,int(plan['working_dps']*1.6));ctx.dps=d+30
    a=g.mpz(1);b=g.mpz(4);pw=arb(1);total=arb(0);n=0
    while True:
        coef=a if n==0 else b
        total+=pw*as_arb(coef)*(11895*n+1286);pw/=-22**3
        if n>=1:a,b=b,((2*n+1)*(13*n*n+13*n+4)*b+3*n*(9*n*n-1)*a)//(n+1)**3
        n+=1
        if n%max(1,plan['steps']//24)==0:
            yield 22**3/(arb(7).sqrt()*total),n,d,n
            if n>1.6*plan['steps']:break
    yield from sato_stream(dict(plan,working_dps=d*2,steps=n*2))

def gpu_blocks(ident,plan):
    import gpu,numpy as np
    kind=fast.ENTRIES[ident]['kind'];cp=gpu.cp
    kernel=gpu.range_kernel
    blocks=gpu.info['blocks'];threads=256
    n=0;chunk=max(1,plan['steps']//20);total=0.;comp=0.
    output=cp.empty(blocks*threads,dtype=cp.float64)
    while True:
        end=n+chunk
        kernel((blocks,),(threads,),(np.int32(gpu.K[kind]),np.int64(n),np.int64(end),output))
        part=math.fsum(output.get());cp.cuda.Stream.null.synchronize()
        y=part-comp;t=total+y;comp=(t-total)-y;total=t;n=end
        if kind=='leibniz':value=4*total
        elif kind=='nilakantha':value=3+total
        elif kind=='basel':value=math.sqrt(6*total)
        elif kind=='eta':value=math.sqrt(12*total)
        else:value=2*math.exp(total)
        yield arb(value),n,16,n

def initialize_gpu_range():
    import gpu,numpy as np
    src=gpu.CUDA.replace('long long N, double*','long long start, long long N, double*').replace('j=tid;j<M','j=start+tid;j<M')
    gpu.range_kernel=gpu.cp.RawKernel(src,'atlas_sum',options=('--std=c++11',))
    output=gpu.cp.empty(256,dtype=gpu.cp.float64)
    gpu.range_kernel((1,),(256,),(np.int32(0),np.int64(1),np.int64(3),output))
    if abs(math.fsum(output.get())-(-1/3+1/5))>1e-14:raise ArithmeticError('GPU range check failed')

def checkpoints(ident,plan,mode):
    e=fast.ENTRIES[ident];seed_n=2
    # A small real approximation protects expensive precision or coefficient initialization.
    value,_=fast.evaluate(ident,seed_n,80,1,plan['backend'])
    yield value,seed_n,80,seed_n
    if mode!='stream':yield from batch(ident,plan,mode);return
    if e['kind'] in ITERATIVE:yield from iterate(ident,plan)
    elif plan['backend']=='cuda':yield from gpu_blocks(ident,plan)
    elif e['kind']=='madhava_correction':yield from corrected_blocks(ident,plan)
    elif e['kind']=='sato7':yield from sato_stream(plan)
    elif e['kind'] in ('machin','madhava','bbp','bellard','base4','rational_blocks'):yield from rational_stream(ident,plan)
    else:yield from hyper_blocks(ident,plan)
