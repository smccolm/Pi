"""Generate a finite y-cruncher expression. Integer weights depend only on term indices."""
from math import gcd, lcm, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent / "campbell"))
from formula import T


def unary(op, x):
    return f"{{{op} : {x}}}"


def array(op, *args):
    return unary(op, "[" + " ".join(map(str, args)) + "]")


def linear(*terms):
    terms = [(n, x) for n, x in terms if n != 0 and x != 0]
    if not terms:
        return 0
    if len(terms) == 1 and terms[0][0] == 1:
        return terms[0][1]
    return array("LinearCombination", *(f"[{n} {x}]" for n, x in terms))


def mul(*args):
    args = [a for a in args if a != 1]
    return array("Multiply", *args) if len(args) > 1 else next(iter(args), 1)


def div(a, b):
    return array("Divide", a, b)


def power(a, n):
    return unary("Square", a) if n == 2 else array("Power", a, n)


def shift(a, bits):
    return array("Shift", a, bits) if bits else a


def dot(coeffs, values):
    """Linear combination with integer weights of any size, in 60-bit limbs."""
    parts = []
    for offset in range(0, max(abs(c).bit_length() for c in coeffs), 60):
        words = [((abs(c) >> offset) & ((1 << 60) - 1)) * (1 if c >= 0 else -1)
                 for c in coeffs]
        part = linear(*zip(words, values))
        if part != 0:
            parts.append((1, shift(part, offset)))
    return linear(*parts)


def integer(n):
    return n if -(1 << 62) < n < 1 << 62 else dot([n], [1])


def merge_term(c, expr):
    # Common denominators have large powers of two. Keep these in the
    # exponent; use the cheap word multiplier for the remaining odd part.
    zeros = (c & -c).bit_length() - 1
    odd = c >> zeros
    if odd.bit_length() <= 62:
        return odd, shift(expr, zeros)
    return 1, mul(shift(integer(odd), zeros), expr)


def campbell(loc):
    sqrt = lambda x: unary("Sqrt", x)
    r5, r13, r17 = [loc("r" + str(i), sqrt(i)) for i in (5, 13, 17)]
    lam = shift(mul(power(linear((1, 1), (1, r5)), 12),
                    power(mul(linear((1, 4), (1, r17)),
                              linear((1, 8), (1, mul(r5, r13))),
                              linear((1, 15), (1, mul(r13, r17)))), 3)), -15)
    q = loc("q", power(lam, 2))
    j = loc("j", div(linear((-64, q)), mul(linear((1, q), (-1, 1)),
                                            power(linear((9, q), (-1, 1)), 3))))
    den = lcm(*(d for _, d in T))
    c = [n * (den // d) for n, d in T]
    pairs = [dot(c[i:i+2], [1, r5]) for i in range(0, 8, 2)]
    t = loc("t", div(linear((1, pairs[0]), (1, mul(pairs[1], r17)),
                            (1, mul(r13, linear((1, pairs[2]), (1, mul(pairs[3], r17)))))),
                     integer(den)))

    # Stable Cardano branch of 27x + J(1-4x)^3 = 0 (Campbell eq. 16).
    rad = sqrt(mul(j, linear((1, j), (-1, 1))))
    iv = loc("iv", array("InvNthRoot", 3, linear((1, 1), (-2, j), (2, rad))))
    x = loc("x", div(linear((-1, j)),
                     power(linear((1, 1), (1, iv), (1, unary("Reciprocal", iv))), 3)))
    s = loc("sx", sqrt(linear((1, 1), (-1, x))))
    k2 = loc("k2", div(x, linear((2, 1), (2, s))))
    v = loc("v", power(linear((1, 1), (1, sqrt(linear((1, 1), (-1, k2))))), 2))
    k1sq = loc("k1sq", power(div(k2, v), 2))
    y = loc("y", linear((4, mul(k1sq, linear((1, 1), (-1, k1sq))))))
    alpha0 = div(linear((1, div(mul(linear((1, 1), (8, x)), s,
                                    linear((1, 1), (-1, t))), 3)), (-4, x), (2, k2)),
                 linear((2, 1), (-8, x)))
    alpha1 = div(linear((4, alpha0), (-2, k2)), v)
    h = loc("h", linear((1, 1), (-4, y)))
    z = loc("z", div(linear((-27, y)), power(h, 3)))
    denom = loc("denom", mul(linear((2, 1), (16, y)), linear((1, 1), (-2, k1sq))))
    d = loc("d", div(linear((1, mul(h, alpha1)), (4, y), (-2, k1sq)), denom))
    scale = loc("scale", div(mul(h, sqrt(div(h, 3315))), denom))
    return d, scale, z


def chudnovsky(loc):
    d = loc("d", div(13591409, 545140134))
    scale = loc("scale", div(linear((426880, unary("Sqrt", 10005))), 545140134))
    z = loc("z", div(-1, 53360**3))
    return d, scale, z


def generate(name, terms, width):
    if min(width, terms) < 1:
        raise ValueError("positive term and block counts required")
    definitions = []

    def loc(key, value):
        definitions.append(f"{{{key} : {value}}}")
        return f'"{key}"'

    d, scale, z = {"Campbell": campbell, "Chudnovsky": chudnovsky}[name](loc)
    powers = {0: 1, 1: z}

    def zp(n):
        if n not in powers:
            half = zp(n // 2)
            powers[n] = loc(f"z{n}", mul(power(half, 2), z if n % 2 else 1))
        return powers[n]

    count = min(terms, width)
    plain = [zp(j) for j in range(count)]
    weighted = [d] + [loc(f"w{j}", mul(zp(j), linear((1, d), (1, j))))
                      for j in range(1, count)]

    def tree(lo, hi):
        if hi - lo <= width:
            # Relative hypergeometric coefficients; one common exact denominator.
            ratios = [((6*k+1)*(2*k+1)*(6*k+5), 72*(k+1)**3) for k in range(lo, hi)]
            weights = [prod(q for _, q in ratios)]
            for p, q in ratios:
                weights.append(weights[-1] * p // q)
            common = gcd(*weights)
            weights = [w // common for w in weights]
            head = dot(weights[:-1], weighted)
            if lo:
                head = linear((1, head), (lo, dot(weights[:-1], plain)))
            return weights[-1], weights[0], head
        blocks = (hi - lo - 1) // width
        mid = lo + width * (1 << (blocks.bit_length() - 1))
        pl, ql, tl = tree(lo, mid)
        pr, qr, tr = tree(mid, hi)
        common = gcd(pl, qr)
        a, b = qr // common, pl // common
        total = linear(merge_term(a, tl), merge_term(b, mul(zp(mid-lo), tr)))
        return b*pr, ql*a, total

    _, q, total = tree(0, terms)
    value = div(mul(scale, integer(q)), total)
    locals_text = "\n".join(definitions)
    return (f'{{NameShort : "Pi" NameLong : "Pi" AlgorithmShort : "{name}Finite" '
            f'AlgorithmLong : "{name} finite expression"\n'
            f'Formula : {{Scope : {{Locals : [\n{locals_text}\n] Formula : {value}}}}}}}\n')
