"""Finite Campbell partial sums via an elliptic transformation and a certified tail."""
import math
from pathlib import Path
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "campbell"))
sys.path.insert(0, str(HERE.parent))
from flint import arb, fmpz, ctx
from formula import parameters, T
from field import BASES, j_coefficients

RATE = 153.87322225539356


def common(values):
    den = math.lcm(*(v.denominator for v in values))
    return [int(v * den) for v in values], den


def radical_data():
    from fractions import Fraction
    return [common(j_coefficients()), common([Fraction(n,d) for n,d in T])]


def seed(j, t):
    # Small positive root. Interval validation uses f'(x) >= 27 on [0,1/4].
    target = ctx.prec
    bits = 240
    x = -j/27
    while bits < target + 32:
        bits *= 2
        with ctx.workprec(min(bits, target)):
            u = x.mid()
            v = j*(1-4*u)**2
            x = -v*(1+8*u)/(27-12*v)
    u = x.mid()
    if not 0 < u < arb(1)/4 or not j < 0:
        raise ArithmeticError("Invalid modular root")
    x = arb(u, (27*u + j*(1-4*u)**3).abs_upper()/27)
    sx = (1-x).sqrt()
    k2 = (1-sx)/2
    alpha = ((1+8*x)*sx*(1-t)/3-4*x+(1+4*x)*k2)/(2*(1-4*x))
    return (1-k2).sqrt(), alpha


def tail(n):
    # Only a few hundred relative bits are needed at the working digit target.
    with ctx.workprec(1024 + n.bit_length()):
        d, scale, z = parameters()
        c = fmpz.bin_uiui(6*n,3*n)*fmpz.bin_uiui(3*n,n)*fmpz.bin_uiui(2*n,n)
        first = arb(c) * (z/1728)**n * (n+d)/scale
        # |h_(k+1)/h_k| < 1, (k+1+d)/(k+d) < 2, n >= 1.
        assert d > 0 and abs(z) < arb(1)/4
        return arb(first.mid(), first.rad() + abs(first)*2*abs(z)/(1-2*abs(z)))


def compute(n, profile=None):
    # When J is expanded in the radical basis it loses about 75 decimal places.
    bits = math.ceil((n*RATE+45)*math.log2(10))
    start = perf_counter()
    with ctx.workprec(bits+360):
        coeffs = radical_data()
        roots = [arb(v).sqrt() for v in BASES]
        j,t = [sum(c*r for c,r in zip(cs, roots))/den for cs,den in coeffs]
        sr = arb(3315).sqrt()
        ready = perf_counter()
        b, alpha = seed(j, t)
        seeded = perf_counter()
        a = arb(1)
        sigma = arb(0)
        # c_1 < 2^-245, c_(i+1)=c_i^2/(4*a_(i+1)), and all a,b>1/2.
        count = 1 + max(0, math.ceil(math.log2((bits+64)/244)))
        for i in range(count):
            c = (a-b)/2
            sigma += (1 << i)*c*c
            a, b = (a+b)/2, (a*b).sqrt()
        # The AGM is enclosed by the final iterates. The remaining weighted
        # squares are bounded by twice the first omitted weighted square.
        c = (a-b)/2
        bound = c.abs_upper()
        omitted = (1 << (count+1))*bound*bound
        sigma = arb(sigma.mid(), sigma.rad() + omitted)
        mean = a.union(b)
        reciprocal = sr*(alpha-sigma)/(mean*mean)
        summed = perf_counter()
        result = 1/(reciprocal-tail(n))
        if result.rel_accuracy_bits() < bits-50:
            raise ArithmeticError(("Insufficient enclosure", bits, result.rel_accuracy_bits()))
        if profile is not None:
            profile.update(radicals=ready-start, seed=seeded-ready, agm=summed-seeded,
                           finish=perf_counter()-summed, iterations=count)
        return result, n, math.ceil(n*RATE)+45, count


if __name__ == "__main__":
    from formula import direct
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("n", nargs="+", type=int)
    p.add_argument("--workers", type=int, default=16)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    ctx.threads = args.workers
    for n in args.n:
        stats = {}
        value = compute(n, stats)[0]
        if args.check:
            with ctx.workdps(math.ceil(n*RATE)+80):
                assert value.overlaps(direct(n)), (n, value-direct(n))
                assert not value.overlaps(arb.pi()), n
        print(n, stats, flush=True)
