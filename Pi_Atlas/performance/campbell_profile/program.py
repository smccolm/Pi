"""Campbell-specific quadratic and quartic elliptic programs. All inputs are formula data."""
import math
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/"campbell_zen4"
sys.path.insert(0,str(OLD))
import kizuna as old
from special import BASES, RATE, common, tail
from field import cubic_coefficients
from formula import T
from fractions import Fraction
from flint import fmpz
from expression import unary,array,linear,mul,div,shift,dot,integer


def square(x):
    return unary("Square",x)


def plus(x,y):
    return linear((1,x),(1,y))


def minus(x,y):
    return linear((1,x),(-1,y))


def rational(cs,den,roots):
    value=dot(cs,roots)
    word=1
    for p,e in fmpz(den).factor():
        for _ in range(e):
            if word*int(p)>=1<<61:
                value=div(value,word)
                word=1
            word*=int(p)
    return div(value,word)


def tail_expr(n):
    m,e=tail(n).mid().man_exp()
    return shift(integer(int(m)),int(e))


def terminal(var,w,t,degree,j,width):
    """F(t)^2 and t(1-t)(F(t)^2)' - t F(t)^2/2 at x=t/16."""
    c=[math.comb(2*i,i)**2 for i in range(degree+1)]
    z=[sum(c[i]*c[k-i] for i in range(k+1)) for k in range(degree+1)]
    deriv=[0]+[k*z[k]-(16*k-8)*z[k-1] for k in range(1,degree+1)]
    x=var("endx",shift(t,-4))
    width=min(width,degree+1)
    powers=[1,x]
    for i in range(2,width+1):
        u=square(powers[i//2]) if i%2==0 else mul(powers[i-1],x)
        powers.append(var(f"endx{i}",u))
    def poly(weights):
        chunks=[dot(weights[i:i+width],powers[:min(width,len(weights)-i)])
                for i in range(0,len(weights),width)]
        result=chunks.pop()
        while chunks:
            result=plus(mul(result,powers[width]),chunks.pop())
        return result
    return linear((1,mul(w,poly(z))),(1<<j,poly(deriv)))


def generate(n,method="quadratic",block=3):
    if method=="baseline":
        return old.program(n)
    ops=[]
    def var(name,expr):
        ops.append(f"{{{name} : {expr}}}")
        return f'"{name}"'
    roots={1:1}
    for k in (5,13,17):
        roots[k]=var(f"r{k}",unary("Sqrt",k))
    for a,b in ((5,17),(5,13),(13,17),(65,17)):
        roots[a*b]=var(f"r{a*b}",mul(roots[a],roots[b]))
    table=[roots[k] for k in BASES]
    u=rational(*common(cubic_coefficients()),table)
    t=rational(*common([Fraction(a,b) for a,b in T]),table)
    # r=(v-1)/(v+1); x=r^2/(3+r^2); s=(1+r^2/3)^(-1/2).
    v=array("InvNthRoot",3,u)
    r=minus(1,div(2,plus(1,v)))
    r2=var("rho",square(r))
    sx=var("sx",unary("Invsqrt",plus(1,div(r2,3))))
    h=minus(1,r2)
    product=mul(linear((1,1),(3,r2)),sx,t)
    tw=tail_expr(n)
    bits=math.ceil((n*RATE+80)*math.log2(10))
    count=max(2,math.ceil(math.log2((bits+48)/245)))
    q0=shift(plus(1,sx),-1)
    if method=="quartic" or method.startswith("series"):
        # W=(alpha-Sigma)/A^2. One step applies two Landen updates with
        # d=(1-r^(1/2))/(1+r^(1/2)), r=B/A.
        w=var("w0",div(linear((1,mul(h,minus(3,sx))),(-2,product)),linear((12,h))))
        t4=minus(1,q0)
        steps=(count+1)//2
        if method.startswith("series"):
            cap=int(method[6:])
            steps=0
            # t starts below 2^-250 and its exponent at least quadruples.
            # The positive coefficients of F(t) are bounded by 1. Those of
            # F^2 and its weighted derivative grow at most quadratically.
            while (bits+160)//(250*4**steps)>cap:
                steps+=1
        for j in range(steps):
            v4=array("InvNthRoot",4,minus(1,t4))
            d=var(f"d{j}",minus(1,div(2,plus(1,v4))))
            d2=var(f"d2x{j}",square(d))
            t4=var(f"d4x{j}",square(d2))
            # (1+d)^4 from the powers reused in the correction.
            factor=square(linear((1,1),(2,d),(1,d2)))
            w=var(f"w{j+1}",linear((1,mul(w,factor)),(-(4 << (2*j)),d2),(-(2 << (2*j)),t4)))
        if method.startswith("series"):
            degree=(bits+160)//(250*4**steps)
            if degree:
                w=terminal(var,w,t4,degree,2*steps,block)
        result=unary("Reciprocal",minus(mul(unary("Sqrt",3315),w),tw))
    else:
        if method!="quadratic" or not 1<=block<=16:
            raise ValueError("Unknown recurrence or block size")
        # Eliminate intermediate P locals over short blocks. Keep each G once.
        # P_i=(P_base+Q_base+6*sum(4^j G_j)+2*4^k G_k)/4^(k+1).
        p,q=1,q0
        gs=[]
        for i in range(count-1):
            k=i%block
            if k==0:
                base=plus(p,q)
                inner=[]
            g=var(f"g{i}",unary("Sqrt",mul(p,q)))
            gs.append(g)
            p=shift(linear((1,base),*inner,(2 << (2*k),g)),-2*(k+1))
            if k==block-1 or i==count-2:
                p=var(f"p{i}",p)
            inner.append((6 << (2*k),g))
            q=g
        # Sum 2^i(P_i-G_i) telescopes to (1+Q0)/2 +
        # sum_{i=0}^{m-2}2^i G_i - 2^(m-1)P_(m-1).
        mean2=shift(plus(p,q),-1)
        numerator=var("num",linear((12,mul(h,mean2))))
        weight=linear((3,1),(-1,sx),(-6,plus(1,q0)),
                      *((-(12<<i),g) for i,g in enumerate(gs[:-1])),(12 << (len(gs)-1),p))
        denom=mul(unary("Sqrt",3315),linear((1,mul(h,weight)),(-2,product)))
        result=div(numerator,minus(denom,mul(numerator,tw)))
    return ('{NameShort : "Pi" NameLong : "Pi" AlgorithmShort : "Campbell13260" '
            'AlgorithmLong : "Campbell 13260 elliptic finite sum"\nFormula : {Scope : {Locals : [\n'
            +"\n".join(ops)+"\n] Formula : "+str(result)+"}}}\n"),(len(gs) if method=="quadratic" else steps)
