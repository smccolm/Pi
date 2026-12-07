"""Campbell, arXiv:2403.07291, equations (7)–(18), r=13260."""
from math import lcm
from flint import arb, ctx


# Coefficients of t_3315 in the basis 1, sqrt(5), sqrt(17), sqrt(85),
# sqrt(13), sqrt(65), sqrt(221), sqrt(1105), in the paper's normalization.
T = (
    (1095255033002752301233099478037584, 2050242335692983321671746996556833),
    (-136434536163779492503565618457696, 2050242335692983321671746996556833),
    (692779168175128551453280427070000, 34854119706780716468419698941466161),
    (1006588064225996719872149534306400, 34854119706780716468419698941466161),
    (400179322879781860521299209248000, 26653150364008783181732710955238829),
    (239369594240980944219359445009600, 26653150364008783181732710955238829),
    (120226784218523863048087030809600, 64729079455449902012779440891294299),
    (1077564413015882021519209726762688, 453103556188149314089456086239060093),
)


def parameters():
    r5,r13,r17=(arb(k).sqrt() for k in (5,13,17))
    r65,r221=r5*r13,r13*r17
    lam=(1+r5)**12*((4+r17)*(8+r65)*(15+r221))**3/32768
    q=lam*lam
    j=-64*q/((q-1)*(9*q-1)**3)
    den=lcm(*(d for _,d in T))
    c=[n*(den//d) for n,d in T]
    t=((c[0]+c[1]*r5)+(c[2]+c[3]*r5)*r17+
       r13*((c[4]+c[5]*r5)+(c[6]+c[7]*r5)*r17))/den

    # Take the small positive root of 27x + J(1-4x)^3 = 0, equation (16).
    # Written this way Newton's numerator does not subtract nearly equal values.
    x=-j/27
    bits=240
    while bits<ctx.prec+32:
        bits*=2
        with ctx.workprec(min(bits,ctx.prec)):
            x0=x.mid()
            v=j*(1-4*x0)**2
            x=-v*(1+8*x0)/(27-12*v)
    xm=x.mid()
    if not 0<xm<arb(1)/4:
        raise ArithmeticError('Unexpected modular root branch')
    # The derivative is at least 27 on this interval, so the residual
    # gives a rigorous enclosure even though Newton used rounded midpoints.
    residual=(27*xm+j*(1-4*xm)**3).abs_upper()/27
    x=arb(xm,residual)
    # Rationalized versions of (13), (14) and 4x-1+sqrt(1-x).
    s=(1-x).sqrt()
    k2=x/(2*(1+s))
    v=(1+(1-k2).sqrt())**2
    k1=k2/v
    k1sq=k1*k1
    y=4*k1sq*(1-k1sq)
    h=1-4*x
    # (1-J)h^3=(1+8x)^2(1-x). Keep alpha scaled by sqrt(3315).
    alpha0=((1+8*x)*s*(1-t)/3-(4*x-2*k2))/(2*h)
    alpha1=(4*alpha0-2*k2)/v
    h=1-4*y
    s=1-2*k1sq
    z=-27*y/(h*h*h)
    denom=2*(8*y+1)*s
    ratio=(h*alpha1+4*y-2*k1sq)/denom
    scale=h*(h/3315).sqrt()/denom
    return ratio,scale,z


def coefficients():
    ratio,scale,z=parameters()
    b=1/scale
    a=ratio*b
    return a,b,z


def direct(n):
    a,b,z=coefficients()
    term=arb(1)
    total=a
    for k in range(1,n):
        term*=z*((2*k-1)*(6*k-5)*(6*k-1))/(72*k**3)
        total+=term*(a+b*k)
    return 1/total
