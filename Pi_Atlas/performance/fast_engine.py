"""Formula-specific native implementations for the one-second experiment.

All summation kernels are finite. No candidate reads a pi constant. The
catalogue's mathematical truncations are retained (summation order may change).
"""
import ast, json, math, os, time, sys
from pathlib import Path
from fractions import Fraction
from concurrent.futures import ThreadPoolExecutor
import flint, gmpy2 as g
from flint import arb,ctx
import native

ROOT=Path(__file__).resolve().parents[1]
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
CAT=json.loads((ROOT/'catalogue.json').read_bytes());ENTRIES={e['id']:e for e in CAT['entries']}
PLANS=json.loads((Path(__file__).parent/'plans.json').read_text())
CPUS=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else os.cpu_count() or 1
POOL=ThreadPoolExecutor(max_workers=CPUS)

def number(expr, typ=arb):
    def visit(n):
        if isinstance(n,ast.Constant) and isinstance(n.value,int):return typ(n.value)
        if isinstance(n,ast.UnaryOp):return -visit(n.operand) if isinstance(n.op,ast.USub) else visit(n.operand)
        if isinstance(n,ast.BinOp):
            a,b=visit(n.left),visit(n.right)
            if isinstance(n.op,ast.Add):return a+b
            if isinstance(n.op,ast.Sub):return a-b
            if isinstance(n.op,ast.Mult):return a*b
            if isinstance(n.op,ast.Div):return a/b
            if isinstance(n.op,ast.Pow):
                if isinstance(n.right,ast.Constant) and isinstance(n.right.value,int):return a**n.right.value
                return a**b
        if isinstance(n,ast.Call) and n.func.id in ['sqrt','log']:
            a=visit(n.args[0])
            if typ is arb and n.func.id=='log':
                x=(a-1)/(a+1);q=x*x
                terms=max(1,math.ceil((ctx.prec+30)/(-math.log2(float(q)))))
                return 2*x*native.sum_fmpq(['1/2'],['3/2'],q,terms,ctx.prec)
            return getattr(a,n.func.id)() if typ is arb else getattr(g,n.func.id)(a)
        raise ValueError('Invalid numeric expression')
    return visit(ast.parse(str(expr),mode='eval').body)

def power(x,p):
    if p=='1':return x
    if p=='-1':return 1/x
    if p=='1/2':return x.sqrt()
    if p=='-1/2':return 1/x.sqrt()
    raise ValueError('Unsupported extraction power')

def tasks(fs,workers):
    if workers<=1:return [f() for f in fs]
    futures=[POOL.submit(f) for f in fs];return [f.result() for f in futures]

def hyp(r,z,A,B,K,N,bits,workers):
    r=[Fraction(x) for x in r]
    # The two contiguous sums carry the constant and n-weighted coefficients.
    # Calls run concurrently; FLINT's own large arithmetic can also use threads.
    fs=[lambda:native.sum_fmpq(r,[1,1,1],z,N,bits)]
    if N>1:fs.append(lambda:native.sum_fmpq([x+1 for x in r],[1,2,2],z,N-1,bits))
    v=tasks(fs,workers);s=A*v[0]
    if N>1:s+=B*z*math.prod(arb(str(x)) for x in r)*v[1]
    return K/s

def rational_blocks(p,N,bits,workers):
    q=number(p['q']);fs=[]
    for c,a,b,k in p['block']:
        def f(c=c,a=a,b=b,k=k):
            r=Fraction(b,a)
            return arb(c)/b**k*native.sum_fmpq([r]*k,[r+1]*k,q,N,bits)
        fs.append(f)
    return power(number(p['scale'])*sum(tasks(fs,workers)),p['power'])

def to_arb(x):
    mantissa, exponent = x.as_mantissa_exp()
    return arb((flint.fmpz(int(mantissa)), int(exponent)))

def matrix_cf(kind,N,workers):
    def merge(x,y):
        a,b,c,d=x;e,f,g0,h=y
        return a*e+b*g0,a*f+b*h,c*e+d*g0,c*f+d*h
    def bs(lo,hi):
        if hi-lo==1:
            j=lo
            if kind=='atan_cf':return g.mpz(0),g.mpz(j*j),g.mpz(1),g.mpz(2*j+1)
            if kind=='brouncker':return g.mpz(0),g.mpz((2*j-1)**2),g.mpz(1),g.mpz(2)
            a=2*((j+1)//2);return g.mpz(0),g.mpz(a*(a-1)),g.mpz(-4),g.mpz(4*(2*j+1))
        m=(lo+hi)//2;return merge(bs(lo,m),bs(m,hi))
    if workers>1 and N>=workers*64:
        edges=[1+i*N//workers for i in range(workers+1)]
        def block(a,b):
            with g.context(allow_release_gil=True):return bs(a,b)
        fs=[POOL.submit(block,edges[i],edges[i+1]) for i in range(workers)]
        blocks=[f.result() for f in fs]
        while len(blocks)>1:blocks=[merge(blocks[j],blocks[j+1]) if j+1<len(blocks) else blocks[j] for j in range(0,len(blocks),2)]
        a,b,c,d=blocks[0]
    else:a,b,c,d=bs(1,N+1)
    t=arb(str(b))/arb(str(d))
    return 3*arb(3).sqrt()/(2*(1-t)) if kind=='asin_cf' else 4/(1+t)

def integral_mpfr(kind,N,dps):
    with g.context(precision=math.ceil((dps+30)*math.log2(10))):
        M=2*N if kind!='integral_gaussian' and kind!='integral_circle' else N
        s=g.mpfr(0)
        if kind=='integral_atan':s=g.mpfr('1.5')
        elif kind=='integral_log':s=1+g.log(g.mpfr(2))
        it=range(M) if kind in ['integral_gaussian','integral_circle'] else range(1,M)
        for j in it:
            x=(g.mpfr(j)+g.mpfr('0.5'))/M if kind in ['integral_gaussian','integral_circle'] else g.mpfr(j)/M
            if kind=='integral_gaussian':v=g.exp(-(x/(1-x))**2)/(1-x)**2
            elif kind=='integral_circle':v=g.sqrt((1-x)*(1+x))
            elif kind=='integral_atan':v=1/(1+x*x)
            elif kind=='integral_dalzell':v=x**4*(1-x)**4/(1+x*x)
            else:v=g.log1p(x*x)/(x*x)
            s+=v if kind in ['integral_gaussian','integral_circle'] else (4 if j%2 else 2)*v
        if kind=='integral_gaussian':v=4*(s/M)**2
        elif kind=='integral_circle':v=4*s/M
        elif kind=='integral_atan':v=4*s/(3*M)
        elif kind=='integral_dalzell':v=g.mpfr(22)/7-s/(3*M)
        else:v=2*(g.log(g.mpfr(2))+s/(3*M))
        return to_arb(v)

def iterations(kind,N,dps,p):
    # MPFR avoids interval-width amplification in the dependent iteration chain.
    with g.context(precision=math.ceil((dps+30)*math.log2(10))):
        one=g.mpfr(1);sqrt=g.sqrt
        if kind=='agm':
            a=one;b=one/sqrt(2);t=one/4;pw=1
            for k in range(N):
                aa=(a+b)/2;b=sqrt(a*b);c=a-aa;t-=pw*c*c;a=aa;pw*=2
                if abs(c)<g.exp2(-g.get_context().precision//2):break
            return to_arb((a+b)**2/(4*t))
        if kind=='quartic':
            y=sqrt(2)-1;a=6-4*sqrt(2);pw=8
            for k in range(N):
                u=sqrt(sqrt(1-y**4));y=y**4/((1+u)*(1+u)*(1+u*u))
                a=a*(1+y)**4-pw*y*(1+y+y*y);pw*=4
                if abs(y)<g.exp2(-g.get_context().precision):break
            return to_arb(1/a)
        if kind=='cubic':
            a=one/3;s=(sqrt(3)-1)/2
            for k in range(N):
                r=3/(1+2*g.rootn(1-s**3,3));s=(r-1)/2;a=r*r*a-g.mpfr(3)**k*(r*r-1)
                if not s:break
            return to_arb(1/a)
        if kind=='nonic':
            a=one/3;r=(sqrt(3)-1)/2;s=g.rootn(1-r**3,3)
            for k in range(N):
                t=1+2*r;u=g.rootn(9*r*(1+r+r*r),3);v=t*t+t*u+u*u;w=27*(1+s+s*s)/v
                a=w*a+g.mpfr(3)**(2*k-1)*(1-w);s=(1-r)**3/((t+2*u)*v);r=g.rootn(1-s**3,3)
                if not s:break
            return to_arb(1/a)
        if kind=='archimedes':
            u=2*sqrt(3);l=g.mpfr(3)
            for k in range(N):u=2*u*l/(u+l);l=sqrt(u*l)
            return to_arb((u+l)/2)
        if kind=='viete':
            r=g.mpfr(0);prod=one
            for k in range(N):r=sqrt(2+r);prod*=r/2
            return to_arb(2/prod)
        if kind in ['atan_cf','asin_cf','brouncker']:
            t=g.mpfr(0)
            for j in range(N,0,-1):
                if kind=='atan_cf':t=g.mpfr(j*j)/(2*j+1+t)
                elif kind=='brouncker':t=g.mpfr((2*j-1)**2)/(2+t)
                else:a=2*((j+1)//2);t=g.mpfr(a*(a-1))/(4*(2*j+1-t))
            return to_arb(3*sqrt(3)/(2*(1-t)) if kind=='asin_cf' else 4/(1+t))
        raise ValueError(kind)

def convolution(kind,N,bits):
    # Exact GMP binomials and term-to-term inner recurrences, not factorial calls.
    total=arb(0);pw=arb(1)
    if kind=='sato7':
        # Hirschhorn, A Sequence Considered by Shaun Cooper, introduction.
        a=g.mpz(1);b=g.mpz(4)
        for n in range(N):
            coef=a if n==0 else b
            total+=pw*arb(str(coef))*(11895*n+1286);pw/=-22**3
            if n>=1:a,b=b,((2*n+1)*(13*n*n+13*n+4)*b+3*n*(9*n*n-1)*a)//(n+1)**3
        return 22**3/(arb(7).sqrt()*total)
    if kind=='trinomial':
        tr=[g.mpz(1),g.mpz(1)]
        for n in range(1,N):tr.append(((2*n+1)*tr[-1]+99*n*tr[-2])//(n+1))
        # A single exact polynomial square computes all binomial convolutions.
        # L=(N-1)!^2; [x^n](sum T_j L/j!^2 x^j)^2 = L^2 c_n/n!^2.
        fac=g.fac(N-1);ratio=fac;coeff=[]
        for j in range(N):
            if j:ratio//=j
            coeff.append(flint.fmpz(str(tr[j]*ratio*ratio)))
        poly=flint.fmpz_poly(coeff);square=poly*poly;fn=g.mpz(1)
        for n in range(N):
            if n:fn*=n
            total+=pw*arb(square[n])*arb(str(fn*fn))*(3*n+1);pw/=-100
        total/=arb(str(fac))**4
        return 25/(8*total)
    for n in range(N):
        if kind=='sato7':
            j=(n+1)//2
            term=g.comb(n,j)**2*g.comb(2*j,n)*g.comb(n+j,j);coef=term
            for j in range(j,n):
                term=term*(n-j)**2*(2*j+2)*(2*j+1)*(n+j+1)//((j+1)**3*(2*j+2-n)*(2*j+1-n));coef+=term
            total+=pw*arb(str(coef))*(11895*n+1286);pw/=-22**3
        elif kind=='trinomial':
            bn=g.mpz(1);coef=g.mpz(0)
            for j in range(n+1):coef+=bn*bn*tr[j]*tr[n-j];bn=bn*(n-j)//(j+1)
            total+=pw*arb(str(coef))*(3*n+1);pw/=-100
        else:
            term=arb(str(g.comb(2*n,n)));coef=term
            for j in range(n):
                term*=arb((n-j)**2*(n+j+1)*(2*j+1)*2888)/((j+1)**3*(2*(n-j)-1)*2890)
                coef+=term
            total+=pw*coef*(41673840*n+4777111);pw/=5780
    return (22**3/(arb(7).sqrt()*total) if kind=='sato7' else 25/(8*total) if kind=='trinomial' else 147758475/(arb(95).sqrt()*total))

def evaluate(ident,N,dps,workers=1,backend='native'):
    e=ENTRIES[ident];kind=e['kind'];p=e['params'];ctx.dps=dps+30
    # FLINT shares its worker pool between concurrent callers. Do not divide
    # the global allowance between component sums; let the pool schedule it.
    ctx.threads=max(1,workers)
    bits=ctx.prec
    if backend=='cuda':
        from gpu import calculate
        return arb(float(calculate(kind,N))), 'CUDA parallel compensated binary64'
    if backend=='compiled':
        from loops import calculate
        return arb(float(calculate(kind,N,workers))), 'compiled parallel compensated binary64'
    if ident in PLANS:
        plan=PLANS[ident];s=native.sum_poly(plan['polys'],N,bits);k=number(plan['scale'])
        if plan.get('reciprocal_scale'):v=power(k/s,'1/2' if plan['power']=='-1/2' else '1')
        else:v=power(number(plan['offset'])+k*s,plan['power'])
        return v,'FLINT integer-polynomial binary splitting'
    if kind in ['hyper','factorial4','borwein25']:
        if kind=='hyper':r=p['r'];z=number(p['z']);A=number(p['A']);B=number(p['B']);K=number(p['K'])
        elif kind=='factorial4':r=['1/4','1/2','3/4'];z=256/number(p['D']);A=number(p['A']);B=number(p['B']);K=number(p['K'])
        else:
            r=['1/6','1/2','5/6'];root=arb(61).sqrt();A=1657145277365+212175710912*root;B=107578229802750+13773980892672*root;C=(5280*(236674+30303*root))**3;z=-1728/C;K=C.sqrt()/12
        return hyp(r,z,A,B,K,N,bits,workers),'FLINT finite contiguous sums with native splitting'
    if kind=='machin':
        fs=[lambda c=c,q=q:arb(c)/q*native.sum_fmpq(['1/2'],['3/2'],-arb(1)/q**2,N,bits) for c,q in p['angles']]
        return sum(tasks(fs,workers)),'parallel native arctangent component sums'
    if kind=='madhava':return 2*arb(3).sqrt()*native.sum_fmpq(['1/2'],['3/2'],-arb(1)/3,N,bits),'native rational-parameter finite sum'
    if kind=='euler_machin':
        fs=[lambda c=c,q=q:arb(c*q)/(q*q+1)*native.sum_fmpq([1],['3/2'],arb(1)/(q*q+1),N,bits) for c,q in [(16,5),(-4,239)]]
        return sum(tasks(fs,workers)),'parallel Euler component sums'
    if kind=='madhava_correction':
        s=native.sum_poly([[1],[1,2],[-1],[1]],N,bits);t=arb(4*N)
        for j in range(p['order']-1,0,-1):t=4*N+4*j*j/t
        return 4*(s+(-1)**N/t),'native binary splitting with rational tail correction'
    if kind in ['bbp','bellard','base4','rational_blocks']:
        if kind=='bbp':p=dict(q='1/16',block=[[4,8,1,1],[-2,8,4,1],[-1,8,5,1],[-1,8,6,1]],scale='1',power='1')
        elif kind=='base4':p=dict(q='-1/4',block=[[2,4,1,1],[2,4,2,1],[1,4,3,1]],scale='1',power='1')
        elif kind=='bellard':p=dict(q='-1/1024',block=[[-32,4,1,1],[-1,4,3,1],[256,10,1,1],[-64,10,3,1],[-4,10,5,1],[-4,10,7,1],[1,10,9,1]],scale='1/64',power='1')
        return rational_blocks(p,N,bits,workers),'parallel native rational block sums'
    if kind in ['atan_cf','asin_cf','brouncker']:
        return matrix_cf(kind,N,workers),'GMP integer matrix binary splitting'
    if kind in ['agm','quartic','cubic','nonic','viete','archimedes']:
        return iterations(kind,N,dps,p),'MPFR roots and fused native arithmetic'
    if kind in ['halfangle','halfangle_asin','nested','growing']:
        with g.context(precision=bits):
            if kind=='halfangle_asin':
                b=1/g.sqrt(g.mpfr(2))
                for j in range(p['depth']):b/=g.sqrt(2*(1+g.sqrt(1-b*b)))
                b=to_arb(b);v=b*native.sum_fmpq(['1/2','1/2'],[1,'3/2'],b*b,N,bits)*arb(2)**(p['depth']+2)
            else:
                L=p['depth'] if kind=='halfangle' else p['depth']-1 if kind=='nested' else N+p['offset'];b=g.mpfr(1)
                for j in range(L):b/=1+g.sqrt(1+b*b)
                b=to_arb(b)
                if kind!='halfangle':b=b/2*native.sum_fmpq(['1/2'],[2],-b*b,N,bits);L+=1
                v=b*native.sum_fmpq(['1/2'],['3/2'],-b*b,N,bits)*arb(2)**(L+2)
        return v,'stable MPFR radical chain plus native finite sums'
    if kind in ['sato7','trinomial','sun_w']:
        label='FLINT exact polynomial convolution' if kind=='trinomial' else 'GMP coefficient recurrence' if kind=='sato7' else 'GMP combinatorics and adjacent inner-term recurrence'
        return convolution(kind,N,bits),label
    if kind=='saha':
        # Product is evaluated by a native rising factorial, not a Python inner loop.
        s=arb(4);lam=number(p['lambda'])
        for n in range(1,N+1):
            a=arb((2*n+1)**2)/(4*(n+lam))-n
            # Exact finite product via arb rising, integer length.
            s+=(1/(n+lam)-arb(4)/(2*n+1))*a.rising(n-1)/arb(str(g.fac(n)))
        return s,'native finite rising factorials'
    if kind.startswith('integral_') and backend=='native':
        return integral_mpfr(kind,N,dps),'MPFR quadrature with native elementary functions'
    if kind=='wallis':
        from loops import calculate
        return arb(float(calculate(kind,N,workers))),'compiled parallel compensated binary64'
    raise ValueError('Missing optimized implementation: '+ident)

def close():POOL.shutdown()
