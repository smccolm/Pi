"""Campbell's finite partial sum using quartic and quadratic Landen updates."""
from fractions import Fraction
import math
from pathlib import Path
import sys

PROFILE=Path(__file__).resolve().parents[1]/"campbell_profile"
sys.path.insert(0,str(PROFILE))
import program as previous
from program import (BASES,RATE,T,array,common,cubic_coefficients,div,dot,integer,
                     linear,minus,mul,plus,rational,shift,square,unary)
from flint import arb,ctx
from formula import parameters


def remainder(n):
    # The finite-tail contribution needs relative accuracy at its own scale.
    # Log-gamma avoids constructing three full binomial coefficients.
    with ctx.workprec(1152+n.bit_length()):
        d,scale,z=parameters()
        log_coef=arb(6*n+1).lgamma()-arb(3*n+1).lgamma()-3*arb(n+1).lgamma()
        first=log_coef.exp()*(z/1728)**n*(n+d)/scale
        omitted=first.abs_upper()*2*abs(z)/(1-2*abs(z))
        return arb(first.mid(),first.rad()+omitted)


def finish(var,w,t,degree,j,width):
    if not degree:
        return w
    # Coefficients of F(t)^2 and of t(1-t)(F^2)' - t F^2/2 at x=t/16.
    c=[math.comb(2*i,i)**2 for i in range(degree+1)]
    z=[sum(c[i]*c[k-i] for i in range(k+1)) for k in range(degree+1)]
    d=[0]+[k*z[k]-(16*k-8)*z[k-1] for k in range(1,degree+1)]
    x=var("endx",shift(t,-4))
    power=[1,x]
    for i in range(2,min(degree,width)+1):
        expr=mul(power[i-1],x) if i%2 else square(power[i//2])
        power.append(var(f"endx{i}",expr))
    def poly(a):
        chunks=[dot(a[i:i+width],power[:min(width,len(a)-i)]) for i in range(0,len(a),width)]
        acc=chunks.pop()
        while chunks:
            acc=plus(mul(acc,power[width]),chunks.pop())
        return acc
    return linear((1,mul(w,poly(z))),(1<<j,poly(d)))


def generate(n,method,width):
    if method.startswith("series"):
        return previous.generate(n,method,width)
    half=method.startswith("mixed")
    cap=int(method.removeprefix("mixed" if half else "quartic"))
    ops=[]
    def var(name,value):
        ops.append(f"{{{name} : {value}}}")
        return f'"{name}"'
    roots={1:1}
    for a in (5,13,17):
        roots[a]=var(f"r{a}",unary("Sqrt",a))
    for a,b in ((5,17),(5,13),(13,17),(65,17)):
        roots[a*b]=var(f"r{a*b}",mul(roots[a],roots[b]))
    table=[roots[a] for a in BASES]
    u=rational(*common(cubic_coefficients()),table)
    coeff=rational(*common([Fraction(a,b) for a,b in T]),table)
    v=array("InvNthRoot",3,u)
    r2=var("rho",square(minus(1,div(2,plus(1,v)))))
    sx=var("sx",unary("Invsqrt",plus(1,div(r2,3))))
    # (1+3*rho)/(1-rho) = 4/(1-rho)-3. This removes a large division
    # with a variable numerator and one full-size product from the seed.
    ratio=minus(div(4,minus(1,r2)),3)
    w=var("w0",div(minus(3,mul(sx,linear((1,1),(2,mul(coeff,ratio))))),12))
    t=shift(minus(1,sx),-1)
    bits=math.ceil((n*RATE+80)*math.log2(10))+160
    bound=250
    j=0
    # t<2^-bound. A quartic update has |d|<t/4 and t_new=d^4.
    # A single quadratic update has |d|<t/2 and t_new=d^2.
    while bits//bound>cap:
        single=half and bits//(2*bound+2)<=cap
        v=unary("Invsqrt",minus(1,t)) if single else array("InvNthRoot",4,minus(1,t))
        d=var(f"d{j}",minus(1,div(2,plus(1,v))))
        d2=var(f"d2x{j}",square(d))
        f=linear((1,1),(2,d),(1,d2))
        if single:
            t=d2
            w=var(f"w{j+1}",linear((1,mul(w,f)),(-(1<<j),d2)))
            j+=1
            bound=2*bound+2
        else:
            t=var(f"d4x{j}",square(d2))
            w=var(f"w{j+2}",linear((1,mul(w,square(f))),(-(4<<j),d2),(-(2<<j),t)))
            j+=2
            bound=4*bound+8
    w=finish(var,w,t,bits//bound,j,width)
    m,e=remainder(n).mid().man_exp()
    value=unary("Reciprocal",minus(mul(unary("Sqrt",3315),w),shift(integer(int(m)),int(e))))
    cfg=('{NameShort : "Pi" NameLong : "Pi" AlgorithmShort : "Campbell13260" '
         'AlgorithmLong : "Campbell 13260 elliptic finite sum"\nFormula : {Scope : {Locals : [\n'
         +"\n".join(ops)+"\n] Formula : "+str(value)+"}}}\n")
    return cfg,(j+1)//2
