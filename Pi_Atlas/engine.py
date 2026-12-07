"""Pi Atlas numerical engine. No formula implementation reads a stored value of pi."""
from __future__ import annotations
import ast
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
import json
import math
import multiprocessing
import os
from pathlib import Path
import platform
import statistics
import sys
import time
sys.path.insert(0,str(Path(__file__).resolve().parent/'vendor'))
import mpmath
import extra_engine

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
CATALOGUE=json.loads((ROOT/'catalogue.json').read_text(encoding='utf-8'))
ENTRIES={e['id']:e for e in CATALOGUE['entries']}

class BudgetExceeded(RuntimeError): pass

def number(ctx, expression):
    """Evaluate only arithmetic in trusted catalogue expressions, with no binary floats."""
    def visit(n):
        if isinstance(n,ast.Constant) and isinstance(n.value,int): return ctx.mpf(n.value)
        if isinstance(n,ast.UnaryOp):
            v=visit(n.operand)
            if isinstance(n.op,ast.USub): return -v
            if isinstance(n.op,ast.UAdd): return v
        if isinstance(n,ast.BinOp):
            a,b=visit(n.left),visit(n.right)
            if isinstance(n.op,ast.Add):return a+b
            if isinstance(n.op,ast.Sub):return a-b
            if isinstance(n.op,ast.Mult):return a*b
            if isinstance(n.op,ast.Div):return a/b
            if isinstance(n.op,ast.Pow):return a**b
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id in ['sqrt','log'] and len(n.args)==1:return getattr(ctx,n.func.id)(visit(n.args[0]))
        raise ValueError('Unsupported catalogue expression')
    return visit(ast.parse(str(expression),mode='eval').body)

def context(dps):
    ctx=mpmath.mp.clone();ctx.dps=int(dps);return ctx

def check_inputs(identifier,steps,dps,params,backend):
    if identifier not in ENTRIES:raise ValueError('Unknown catalogue ID')
    if not isinstance(steps,int) or isinstance(steps,bool) or not 1<=steps<=100000:raise ValueError('Steps must be an integer from 1 to 100000')
    if not isinstance(dps,int) or not 30<=dps<=20000:raise ValueError('Working precision must be from 30 to 20000 decimal digits')
    if backend not in ['recurrence','binary','parallel']:raise ValueError('Unknown backend')
    if backend!='recurrence' and identifier!='PI-HYP-018':raise ValueError('Binary splitting backends belong to PI-HYP-018')
    p=dict(ENTRIES[identifier]['params'])
    for key,value in (params or {}).items():
        if key not in ['depth','offset','lambda'] or key not in p:raise ValueError('Unsupported parameter override')
        if key in ['depth','offset']:
            if not isinstance(value,int) or not 0<=value<=10000:raise ValueError('Depth/offset must be an integer from 0 to 10000')
            if identifier=='PI-CMP-001' and value<1:raise ValueError('Nested fixed depth must be at least 1')
        elif not isinstance(value,(int,float)) or not math.isfinite(value) or not 0<value<=1000:raise ValueError('lambda must be positive and at most 1000')
        p[key]=value
    return p

def merge_bs(left,right):
    p,q,t=left;r,s,u=right
    return p*r,q*s,t*s+p*u

def chud_bs(a,b):
    if b-a==1:
        if a==0:return 1,1,13591409
        p=(6*a-5)*(2*a-1)*(6*a-1)
        q=a*a*a*(640320**3//24)
        t=p*(13591409+545140134*a)
        return p,q,-t if a%2 else t
    m=(a+b)//2
    return merge_bs(chud_bs(a,m),chud_bs(m,b))

def chud_binary(ctx,n,workers=1):
    if workers<=1 or n<2:
        p,q,t=chud_bs(0,n)
    else:
        workers=min(int(workers),8,n)
        edges=[i*n//workers for i in range(workers+1)]
        # Includes creation, serialization, reduction and shutdown in caller timing.
        with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn')) as pool:
            futures=[pool.submit(chud_bs,edges[i],edges[i+1]) for i in range(workers)]
            blocks=[f.result() for f in futures]
        p,q,t=blocks[0]
        for block in blocks[1:]:p,q,t=merge_bs((p,q,t),block)
    return ctx.mpf(q)*426880*ctx.sqrt(10005)/t

def compute(identifier,steps,dps=100,params=None,backend='recurrence',workers=2,seconds=15):
    """Fresh computation of one approximant, including coefficient/radical setup."""
    start=time.perf_counter()
    p=check_inputs(identifier,steps,dps,params,backend)
    ctx=context(dps);kind=ENTRIES[identifier]['kind'];N=steps
    deadline=start+seconds
    def tick(i):
        if i%128==0 and time.perf_counter()>deadline:raise BudgetExceeded('Computation exceeded the time budget')
    setup=0.0
    def half(depth):
        a=ctx.mpf(1)
        for j in range(depth):
            tick(j);a/=1+ctx.sqrt(1+a*a)
        return a
    def atan_sum(x):
        power=x;s=ctx.mpf(0);x2=-x*x
        for n in range(N):tick(n);s+=power/(2*n+1);power*=x2
        return s
    def euler_atan(x):
        t=x/(1+x*x);s=ctx.mpf(0);z=x*x/(1+x*x)
        for n in range(N):tick(n);s+=t;t*=2*(n+1)*z/(2*n+3)
        return s
    if kind in extra_engine.KINDS:value=extra_engine.evaluate(kind,ctx,N,p,tick,number)
    elif kind=='leibniz':value=4*atan_sum(ctx.mpf(1))
    elif kind=='nilakantha':
        value=ctx.mpf(3)
        for n in range(1,N+1):tick(n);value+=ctx.mpf(4 if n%2 else -4)/((2*n)*(2*n+1)*(2*n+2))
    elif kind in ['basel','eta']:
        s=ctx.mpf(0)
        for n in range(1,N+1):tick(n);s+=ctx.mpf(1 if kind=='basel' or n%2 else -1)/(n*n)
        value=ctx.sqrt((6 if kind=='basel' else 12)*s)
    elif kind=='wallis':
        value=ctx.mpf(2)
        for n in range(1,N+1):tick(n);value*=ctx.mpf(4*n*n)/(4*n*n-1)
    elif kind=='viete':
        r=ctx.mpf(0);prod=ctx.mpf(1)
        for n in range(N):tick(n);r=ctx.sqrt(2+r);prod*=r/2
        value=2/prod
    elif kind=='brouncker':
        f=ctx.mpf(0)
        for n in range(N,0,-1):tick(n);f=ctx.mpf((2*n-1)**2)/(2+f)
        value=4/(1+f)
    elif kind=='machin':value=sum(c*atan_sum(ctx.mpf(1)/q) for c,q in p['angles'])
    elif kind=='madhava':value=6*atan_sum(1/ctx.sqrt(3))
    elif kind=='euler':value=4*euler_atan(ctx.mpf(1))
    elif kind=='euler_machin':value=16*euler_atan(ctx.mpf(1)/5)-4*euler_atan(ctx.mpf(1)/239)
    elif kind=='arcsin':
        t=ctx.mpf(3);s=ctx.mpf(0)
        for n in range(N):tick(n);s+=t;t*=ctx.mpf((2*n+1)**2)/(8*(n+1)*(2*n+3))
        value=s
    elif kind=='brink':
        t=ctx.mpf(1);s=ctx.mpf(0)
        for n in range(N):
            tick(n);s+=(5*n+3)*t
            t*=ctx.mpf((n+1)*(2*n+1)*(2*n+2))/(2*(3*n+3)*(3*n+4)*(3*n+5))
        value=s
    elif kind in ['hyper','factorial4']:
        A=number(ctx,p['A']);B=number(ctx,p['B']);K=number(ctx,p['K'])
        if kind=='factorial4':rs=[ctx.mpf(1)/2,ctx.mpf(1)/4,ctx.mpf(3)/4];z=256/number(ctx,p['D'])
        else:rs=[number(ctx,r) for r in p['r']];z=number(ctx,p['z'])
        setup=time.perf_counter()-start;t=ctx.mpf(1);s=ctx.mpf(0)
        for n in range(N):tick(n);s+=(A+B*n)*t;t*=z*(n+rs[0])*(n+rs[1])*(n+rs[2])/(n+1)**3
        value=K/s
    elif kind in ['chudnovsky','borwein25']:
        if kind=='chudnovsky' and backend!='recurrence':value=chud_binary(ctx,N,workers if backend=='parallel' else 1)
        else:
            if kind=='chudnovsky':A=ctx.mpf(13591409);B=ctx.mpf(545140134);C=ctx.mpf(640320)**3
            else:
                r=ctx.sqrt(61);A=1657145277365+212175710912*r;B=107578229802750+13773980892672*r;C=(5280*(236674+30303*r))**3
            setup=time.perf_counter()-start;t=ctx.mpf(1);s=ctx.mpf(0)
            for n in range(N):
                tick(n);s+=(A+B*n)*t
                t*=-ctx.mpf(24*(6*n+1)*(2*n+1)*(6*n+5))/((n+1)**3*C)
            value=ctx.sqrt(C)/(12*s)
    elif kind in ['bbp','bellard','base4']:
        s=ctx.mpf(0);power=ctx.mpf(1)
        for n in range(N):
            tick(n)
            if kind=='bbp':term=ctx.mpf(4)/(8*n+1)-ctx.mpf(2)/(8*n+4)-ctx.mpf(1)/(8*n+5)-ctx.mpf(1)/(8*n+6);ratio=ctx.mpf(1)/16
            elif kind=='base4':term=ctx.mpf(2)/(4*n+1)+ctx.mpf(2)/(4*n+2)+ctx.mpf(1)/(4*n+3);ratio=-ctx.mpf(1)/4
            else:term=(-ctx.mpf(32)/(4*n+1)-ctx.mpf(1)/(4*n+3)+ctx.mpf(256)/(10*n+1)-ctx.mpf(64)/(10*n+3)-ctx.mpf(4)/(10*n+5)-ctx.mpf(4)/(10*n+7)+ctx.mpf(1)/(10*n+9))/64;ratio=-ctx.mpf(1)/1024
            s+=power*term;power*=ratio
        value=s
    elif kind=='guillera':
        t=ctx.mpf(1);s=ctx.mpf(0)
        for n in range(N):
            tick(n);s+=t*(820*n*n+180*n+13)
            t*=-ctx.mpf((2*n+1)**5)/(32768*(n+1)**5)
        value=ctx.sqrt(128/s)
    elif kind=='halfangle_asin':
        s=1/ctx.sqrt(2)
        for j in range(p['depth']):tick(j);s/=ctx.sqrt(2*(1+ctx.sqrt(1-s*s)))
        setup=time.perf_counter()-start;t=s;total=ctx.mpf(0)
        for n in range(N):
            tick(n);total+=t;t*=ctx.mpf((2*n+1)**2)*s*s/(2*(n+1)*(2*n+3))
        value=ctx.ldexp(total,p['depth']+2)
    elif kind=='halfangle':
        a=half(p['depth']);setup=time.perf_counter()-start;value=ctx.ldexp(atan_sum(a),p['depth']+2)
    elif kind in ['nested','growing']:
        L=p['depth']-1 if kind=='nested' else N+p['offset'];b=half(L);setup=time.perf_counter()-start
        t=b/2;h=ctx.mpf(0)
        for k in range(1,N+1):tick(k);h+=t;t*=-(2*k-1)*b*b/(2*(k+1))
        value=ctx.ldexp(atan_sum(h),L+3)
    elif kind=='archimedes':
        u=2*ctx.sqrt(3);l=ctx.mpf(3)
        for k in range(N):tick(k);u=2*u*l/(u+l);l=ctx.sqrt(u*l)
        value=(u+l)/2
    elif kind=='agm':
        a=ctx.mpf(1);b=1/ctx.sqrt(2);t=ctx.mpf(1)/4;pwr=1
        for k in range(N):
            tick(k);an=(a+b)/2;bn=ctx.sqrt(a*b);t-=pwr*(a-an)**2;a,b=an,bn;pwr*=2
            if a==b:break
        value=(a+b)**2/(4*t)
    elif kind=='cubic':
        a=ctx.mpf(1)/3;s=(ctx.sqrt(3)-1)/2;pwr=1
        for k in range(N):
            tick(k);r=3/(1+2*ctx.root(1-s**3,3));s=(r-1)/2;a=r*r*a-pwr*(r*r-1);pwr*=3
            if s==0:break
        value=1/a
    elif kind=='quartic':
        a=6-4*ctx.sqrt(2);y=ctx.sqrt(2)-1;pwr=8
        for k in range(N):
            tick(k);root=ctx.sqrt(ctx.sqrt(1-y**4));y=(1-root)/(1+root);a=a*(1+y)**4-pwr*y*(1+y+y*y);pwr*=4
            if y==0:break
        value=1/a
    elif kind=='saha':
        lam=ctx.mpf(str(p['lambda']));value=ctx.mpf(4)
        for n in range(1,N+1):
            tick(n);a=ctx.mpf((2*n+1)**2)/(4*(n+lam))-n;prod=ctx.mpf(1)/n
            for j in range(n-1):tick(j);prod*= (a+j)/(j+1)
            value+=(1/(n+lam)-ctx.mpf(4)/(2*n+1))*prod
    elif kind=='integral_atan':
        M=2*N;s=ctx.mpf(1)+ctx.mpf(1)/2
        for j in range(1,M):tick(j);x=ctx.mpf(j)/M;s+=(4 if j%2 else 2)/(1+x*x)
        value=4*s/(3*M)
    elif kind in ['integral_circle','integral_gaussian']:
        s=ctx.mpf(0)
        for j in range(N):
            tick(j);x=(ctx.mpf(j)+ctx.mpf(1)/2)/N
            if kind=='integral_circle':s+=ctx.sqrt(1-x*x)
            else:s+=ctx.exp(-(x/(1-x))**2)/(1-x)**2
        value=4*s/N if kind=='integral_circle' else 4*(s/N)**2
    else:raise ValueError('No implementation')
    if time.perf_counter()>deadline:raise BudgetExceeded('Computation exceeded the time budget')
    return value,{'compute_seconds':time.perf_counter()-start,'setup_seconds':setup,'working_dps':dps,'steps':N,'backend':backend,'params':p}

@lru_cache(maxsize=12)
def reference_interval(digits):
    """Certified integer bounds for pi from alternating Machin sums.

    Each scaled rational summand is floored using exact integer division.
    The sum of discarded fractions and the alternating tail is bounded by
    (term count + 1) units per angle. No floating point is used here.
    """
    D=10**digits;center=0;radius=0;counts=[]
    for coefficient,q in [(16,5),(-4,239)]:
        qpower=q;n=0;s=0
        while True:
            term=D//((2*n+1)*qpower)
            if term==0:break
            s+=term if n%2==0 else -term
            n+=1;qpower*=q*q
        center+=coefficient*s;radius+=abs(coefficient)*(n+1);counts.append(n)
    return center-radius,center+radius,D,counts

def mpf_fraction(value):
    sign,mantissa,exponent,_=value._mpf_
    numerator=-mantissa if sign else mantissa
    return Fraction(numerator<<exponent,1) if exponent>=0 else Fraction(numerator,1<<(-exponent))

def accuracy(value,dps):
    """Prefix comparison is exact against the certified reference interval.

    Absolute error score is a numerical rendering of a rational upper bound.
    Results are capped at dps-15 to avoid presenting exhausted precision as
    additional evidence of convergence.
    """
    started=time.perf_counter();cap=dps-15;lo,hi,D,counts=reference_interval(dps+20)
    v=mpf_fraction(value);scale=10**cap
    a=v.numerator*scale//v.denominator
    rlo=lo*scale//D;rhi=hi*scale//D
    if rlo!=rhi:raise ArithmeticError('Reference interval straddles a decimal boundary at the requested cap')
    sa=str(a).zfill(cap+1);sr=str(rlo).zfill(cap+1)
    common=0
    if len(sa)==len(sr):
        for x,y in zip(sa,sr):
            if x!=y:break
            common+=1
    integer_match=common>=len(sr)-cap
    prefix=max(0,common-(len(sr)-cap)) if integer_match else 0
    err=max(abs(v-Fraction(lo,D)),abs(v-Fraction(hi,D)))
    ctx=context(dps+30);er=ctx.mpf(err.numerator)/err.denominator
    score=float(-ctx.log10(er)) if er else float(cap)
    score=max(0.0,min(float(cap),score))
    absolute_digits=max(0,min(cap,int(math.floor(score))))
    # Make the integer count exact even at a decimal-power boundary.
    while absolute_digits>0 and err.numerator*10**absolute_digits>err.denominator:
        absolute_digits-=1
    while absolute_digits<cap and err.numerator*10**(absolute_digits+1)<=err.denominator:
        absolute_digits+=1
    text=sa[:-cap]+'.'+sa[-cap:]
    return {'matching_digits':min(prefix,cap),'integer_part_matches':integer_match,'absolute_digits':absolute_digits,'accuracy_score':score,'absolute_error_upper':ctx.nstr(er,12),'precision_capped':absolute_digits>=cap or prefix>=cap,'verification_cap':cap,'value':text[:min(len(text),1202)],'value_truncated':len(text)>1202,'reference_terms':counts,'verification_seconds':time.perf_counter()-started,'verification':'Exact decimal-prefix comparison against an integer Machin enclosure. Error bound concerns this finite computed value, not a proof of the infinite identity.'}

def run_one(identifier,steps=5,dps=100,params=None,backend='recurrence',workers=2,seconds=15):
    value,stats=compute(identifier,steps,dps,params,backend,workers,seconds)
    stats.update(accuracy(value,dps));stats['id']=identifier;stats['name']=ENTRIES[identifier]['name'];return stats

def recommended_precision(identifier,steps,params=None):
    e=ENTRIES[identifier];p=dict(e['params']);p.update(params or {});kind=e['kind']
    if kind in ['halfangle','nested','halfangle_asin']:return min(20000,max(100,math.ceil(0.603*(p['depth']+1)*steps)+60))
    if kind=='growing':return min(20000,max(100,math.ceil(0.603*steps*(steps+p['offset']+2))+60))
    if kind in ['agm','cubic','quartic','nonic']:return min(20000,max(100,int(5*({'agm':2,'cubic':3,'quartic':4,'nonic':9}[kind]**min(steps,15)))+50))
    return min(20000,max(100,steps*26+50))

def profile(identifiers,steps=8,dps=200,auto_precision=True,params=None,seconds=30):
    started=time.perf_counter();rows=[]
    for identifier in identifiers:
        for n in range(1,steps+1):
            left=seconds-(time.perf_counter()-started)
            if left<=0:return {'rows':rows,'status':'budget reached'}
            precision=recommended_precision(identifier,n,params) if auto_precision else dps
            try:rows.append(run_one(identifier,n,precision,params,seconds=left))
            except BudgetExceeded:return {'rows':rows,'status':'budget reached'}
    return {'rows':rows,'status':'complete'}

def target_run(identifier,digits=100,backend='recurrence',workers=2,params=None,seconds=15,max_steps=100000,repeats=3):
    if not 1<=digits<=19000:raise ValueError('Target must be from 1 to 19000 digits')
    start=time.perf_counter();dps=max(50,digits+40);n=1;attempts=[];last=None
    while n<=max_steps:
        left=seconds-(time.perf_counter()-start)
        if left<=0:break
        try:row=run_one(identifier,n,dps,params,backend,workers,left)
        except BudgetExceeded:break
        attempts.append({'steps':n,'matching_digits':row['matching_digits'],'compute_seconds':row['compute_seconds']});last=row
        if row['matching_digits']>=digits:
            durations=[row['compute_seconds']];verification=row['verification_seconds']
            for repeat in range(max(0,repeats-1)):
                left=seconds-(time.perf_counter()-start)
                if left<=0:break
                try:
                    value,st=compute(identifier,n,dps,params,backend,workers,left);durations.append(st['compute_seconds'])
                    # Check each timed result; verification is not in compute_seconds.
                    checked=accuracy(value,dps)
                    if checked['matching_digits']<digits:raise ArithmeticError('Repeated computation lost required digits')
                except BudgetExceeded:break
            return {'id':identifier,'backend':backend,'workers':workers if backend=='parallel' else 1,'target_digits':digits,'status':'target reached','steps':n,'matching_digits':row['matching_digits'],'working_dps':dps,'median_compute_seconds':statistics.median(durations),'repeat_seconds':durations,'verification_seconds':verification,'search_and_verify_seconds':time.perf_counter()-start,'attempts':attempts,'step_selection':'doubling search; sufficient step count, not necessarily minimal'}
        if ENTRIES[identifier]['kind'] in ['agm','cubic','quartic'] and n>=32:break
        if ENTRIES[identifier]['kind']=='saha' and n>=2048:break
        n*=2
    return {'id':identifier,'backend':backend,'target_digits':digits,'status':'budget reached; target not reached','steps':last['steps'] if last else 0,'matching_digits':last['matching_digits'] if last else 0,'search_and_verify_seconds':time.perf_counter()-start,'attempts':attempts}

def environment():
    return {'python':sys.version.split()[0],'mpmath':mpmath.__version__,'platform':platform.platform(),'machine':platform.machine(),'processor':platform.processor(),'logical_cpus':os.cpu_count(),'arithmetic_backend':mpmath.libmp.BACKEND,'timing':'perf_counter wall seconds; fresh compute includes setup; verification and target search reported separately; no claim of optimal implementation'}

def bbp_hex(position=0,count=12):
    """Remote hex extraction with guard digits and an independent decimal enclosure check.

    Position zero denotes the first hexadecimal digit after the point.
    Does not need the preceding digits to generate its candidate. Verification
    deliberately does generate a prefix and is timed separately.
    """
    if not 0<=position<=10000 or not 1<=count<=50:raise ValueError('Position 0..10000, count 1..50')
    ctx=context(max(60,count*2+30));start=time.perf_counter()
    def component(j):
        s=ctx.mpf(0)
        for k in range(position+1):
            den=8*k+j;s=(s+ctx.mpf(pow(16,position-k,den))/den)%1
        power=ctx.mpf(1)/16
        for k in range(position+1,position+count+55):s+=power/(8*k+j);power/=16
        return s%1
    x=(4*component(1)-2*component(4)-component(5)-component(6))%1
    candidate=''
    for _ in range(count):x*=16;d=int(x);candidate+='0123456789ABCDEF'[d];x-=d
    elapsed=time.perf_counter()-start;vstart=time.perf_counter()
    lo,hi,D,_=reference_interval(math.ceil((position+count)*math.log10(16))+35)
    scale=16**(position+count);a=lo*scale//D;b=hi*scale//D
    verified=a==b and f'{a%(16**count):0{count}X}'==candidate
    return dict(position=position,count=count,hex=candidate,verified=verified,compute_seconds=elapsed,verification_seconds=time.perf_counter()-vstart,verification='Exact integer enclosure after a separate Machin computation; excluded from extraction timing.')
