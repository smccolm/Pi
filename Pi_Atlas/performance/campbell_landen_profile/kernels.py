"""Denormalized Campbell AGM and explicitly truncated elliptic end corrections."""
from fractions import Fraction
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "campbell_twenty"))
import elliptic as old
from elliptic import (BASES, RATE, T, array, common, cubic_coefficients, div, dot,
                      finish, integer, linear, minus, mul, plus, rational, remainder,
                      shift, square, unary)


def generate(n, method, width):
    if method.startswith(("mixed", "quartic")):
        return old.generate(n, method, width)
    mode, cap = method.split("-")
    cap = int(cap)
    ops = []
    def var(name, expr):
        ops.append(f"{{{name} : {expr}}}")
        return f'"{name}"'
    roots = {1: 1}
    for a in (5, 13, 17):
        roots[a] = var(f"r{a}", unary("Sqrt", a))
    for a, b in ((5, 17), (5, 13), (13, 17), (65, 17)):
        roots[a*b] = var(f"r{a*b}", mul(roots[a], roots[b]))
    basis = [roots[k] for k in BASES]
    u = rational(*common(cubic_coefficients()), basis)
    coeff = rational(*common([Fraction(a,b) for a,b in T]), basis)
    rho = var("rho", square(minus(1, div(2, plus(1, array("InvNthRoot", 3, u))))))
    sx = var("sx", unary("Invsqrt", plus(1, div(rho, 3))))
    ratio = minus(div(4, minus(1, rho)), 3)
    seed_factor = linear((1, 1), (2, mul(coeff, ratio)))
    alpha = var("alpha", div(minus(3, mul(sx, seed_factor)), 12))
    t0 = var("tzero", shift(minus(1, sx), -1))
    bits = math.ceil((n*RATE + 80)*math.log2(10)) + 160
    bound = 250
    m = 0
    if mode == "means":
        # P=a^2, Q=b^2. The full weighted sum of squared AGM differences
        # telescopes to (P0+Q0)/2 + sum(2^i G_i) - 2^(m-1) P_m.
        p, q = 1, minus(1, t0)
        initial = shift(plus(p, q), -1)
        gs = []
        while bits // bound > cap:
            g = var(f"g{m}", unary("Sqrt", mul(p, q)))
            p = var(f"p{m}", shift(linear((1,p), (1,q), (2,g)), -2))
            q = g
            gs.append(g)
            m += 1
            bound = 2*bound + 2
        weight = alpha if not m else linear((1,alpha), (-1,initial),
                    *((-(1<<i),g) for i,g in enumerate(gs[:-1])), (1<<(m-1),p))
        gap = t0 if not m else minus(p,q)
        updates = m
    elif mode in ("fourmean", "symmetric", "paired", "unscaled"):
        # l=sqrt(a), A=l^4. With z=(l-r)/2 and l'=(l+r)/2, r'^4=l'^4-z^4.
        # Three times each pair's sigma increment is 2A-Z-2A'+4Z'.
        # All interior Z terms cancel under the successive 4^i weights.
        l, p, gap = 1, 1, t0
        means = []
        symmetric = mode != "fourmean"
        unscaled = mode == "unscaled"
        while bits // ((2*bound if symmetric else bound)) > cap:
            r = var(f"rmean{m}", unary("Reciprocal", array("InvNthRoot",4,minus(p,gap))))
            z = minus(l,r) if unscaled else shift(minus(l,r), -1)
            l = var(f"l{m}", plus(l,r) if unscaled else shift(plus(l,r), -1))
            p = var(f"a{m}", square(square(l)))
            gap = var(f"z{m}", square(square(z)))
            means.append(p)
            m += 2
            bound = 4*bound + 8
        if m and unscaled:
            # Coordinates are scaled by 2^(m/2) and fourth powers by 2^(2m).
            # Fold every per-round power of two into one weighted sum.
            s = m//2
            adjust = 2*s+1
            dif = linear((3<<adjust,alpha), (-(2<<adjust),1),(1<<adjust,t0),
                         *((-(3<<(2*(s-i))),a) for i,a in enumerate(means[:-1],1)),
                         (1,p),(-2,gap))
            weight = shift(div(dif,3),2*m-adjust)
        elif m:
            sigma3 = linear((2,1), (-1,t0),
                       *((6*4**i,a) for i,a in enumerate(means[:-1])),
                       (-(1<<(m-1)),p), (1<<m,gap))
            weight = div(linear((3,alpha), (-1,sigma3)),3)
        else:
            weight = alpha
        updates = m//2
    else:
        raise ValueError(mode)
    degree = bits // bound
    mant, exp = remainder(n).mid().man_exp()
    tail = shift(integer(int(mant)),int(exp))
    if mode in ("symmetric", "paired", "unscaled"):
        # M=(P+Q)/2, h=(P-Q)/(P+Q). Interchanging the means flips h, so
        # both terminal functions are even. In x=h^2/64 the elliptic
        # period has integer coefficients binom(4k,2k)*binom(2k,k).
        degree = bits // (2*bound)
        mid = var("meanmid", minus(p, shift(gap,-1)))
        if not degree:
            result = div(mid, minus(mul(unary("Sqrt",3315),weight),mul(tail,mid)))
        else:
            inv = var("imid",unary("Reciprocal",mid))
            x = var("xterm",square(shift(mul(gap,inv),-4)))
            c = [math.comb(4*k,2*k)*math.comb(2*k,k) for k in range(degree+1)]
            z = [sum(c[i]*c[k-i] for i in range(k+1)) for k in range(degree+1)]
            d = [0]+[2*k*z[k]-64*(2*k-1)*z[k-1] for k in range(1,degree+1)]
            width = min(width, degree+1)
            power = [1,x]
            for k in range(2,min(degree,width)+1):
                expr = mul(x,power[k-1]) if k%2 else square(power[k//2])
                power.append(var(f"xp{k}",expr))
            w = var("normw",mul(weight,inv))
            def chunks(coeffs, basis):
                return [dot(coeffs[i:i+width],basis[:min(width,len(coeffs)-i)])
                        for i in range(0,len(coeffs),width)]
            def horner(parts):
                acc = parts.pop()
                while parts:
                    acc = plus(mul(acc,power[width]),parts.pop())
                return acc
            if mode in ("paired", "unscaled"):
                weighted = [w] + [var(f"wx{k}",mul(w,power[k])) for k in range(1,min(degree+1,width))]
                parts = [linear((1,a),(1<<m,b)) for a,b in zip(chunks(z,weighted),chunks(d,power))]
                answer = horner(parts)
            else:
                answer = linear((1,mul(w,horner(chunks(z,power)))),(1<<m,horner(chunks(d,power))))
            result = unary("Reciprocal",minus(mul(unary("Sqrt",3315),answer),tail))
    elif degree:
        invp = var("invp", unary("Reciprocal",p)) if m else 1
        total = finish(var, mul(weight,invp),mul(gap,invp),degree,m,width)
        result = unary("Reciprocal",minus(mul(unary("Sqrt",3315),total),tail))
    else:
        # Scale out P once. No division by a changing mean inside the loop.
        result = div(p,minus(mul(unary("Sqrt",3315),weight),mul(tail,p)))
    return ('{NameShort : "Pi" NameLong : "Pi" AlgorithmShort : "Campbell13260" '
            'AlgorithmLong : "Campbell 13260 elliptic finite sum"\nFormula : {Scope : {Locals : [\n'
            + "\n".join(ops) + "\n] Formula : " + str(result) + "}}}\n"), updates
