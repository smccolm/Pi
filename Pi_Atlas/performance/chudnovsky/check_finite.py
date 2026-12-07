"""Compare finite prefixes (including their truncation error) to a direct factorial sum."""
from fractions import Fraction
from math import factorial

from kernel import Prefix
from flint import arb,ctx


def check():
    ends=(1,2,3,7,31,32,127,128,129,400,412)
    references={}
    partial=Fraction()
    with ctx.workdps(6300):
        for k in range(ends[-1]):
            partial+=Fraction((-1)**k*factorial(6*k)*(13591409+545140134*k),
                              factorial(3*k)*factorial(k)**3*640320**(3*k))
            if k+1 in ends:
                references[k+1]=426880*arb(10005).sqrt()*arb(partial.denominator)/arb(partial.numerator)
        for workers,cancel in [(1,0),(8,32),(32,0)]:
            p=Prefix(workers,cancel)
            try:
                for n in ends:
                    p.extend(n)
                    actual,measured,precision,_=p.value()
                    assert measured==n and abs(actual-references[n])<arb(10)**(3-precision),n
            finally:
                p.close()
    print('33 finite results agree with the direct factorial sum.')


if __name__=='__main__':
    check()
