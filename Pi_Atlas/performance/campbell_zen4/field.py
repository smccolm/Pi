"""Exact derivation of Campbell's J in Q(sqrt(5),sqrt(17),sqrt(13))."""
from fractions import Fraction
from math import prod

BASES = tuple(prod(v for i, v in enumerate((5,17,13)) if k & (1 << i)) for k in range(8))


def basis(k, value=1):
    return tuple(Fraction(value if i == k else 0) for i in range(8))


def add(a, b):
    return tuple(x+y for x,y in zip(a,b))


def mul(a, b):
    out = [Fraction(0)]*8
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i ^ j] += x*y*BASES[i & j]
    return tuple(out)


def power(x, n):
    r = basis(0)
    while n:
        if n & 1:
            r = mul(r, x)
        n >>= 1
        if n:
            x = mul(x, x)
    return r


def inverse(x):
    num = basis(0)
    for k in (1,2,4):
        conj = tuple(-v if i & k else v for i,v in enumerate(x))
        num, x = mul(num, conj), mul(x, conj)
    assert not any(x[1:])
    return tuple(v/x[0] for v in num)


def lam_coefficients():
    def factor(c, index):
        return add(basis(0,c), basis(index))
    tmp = mul(mul(factor(4,2),factor(8,5)),factor(15,6))
    return mul(mul(power(factor(1,1),12),power(tmp,3)),basis(0,Fraction(1,32768)))


def j_coefficients():
    lam = lam_coefficients()
    q = mul(lam,lam)
    den = mul(add(q,basis(0,-1)), power(add(mul(q,basis(0,9)),basis(0,-1)),3))
    return mul(mul(basis(0,-64),q),inverse(den))


def cubic_coefficients():
    # v^-3 = (lambda+1)/(lambda-1) * ((3lambda-1)/(3lambda+1))^3.
    L = lam_coefficients()
    three = mul(basis(0,3),L)
    ratio = mul(add(three,basis(0,-1)),inverse(add(three,basis(0,1))))
    return mul(mul(add(L,basis(0,1)),inverse(add(L,basis(0,-1)))),power(ratio,3))
