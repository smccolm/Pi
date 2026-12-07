"""Exact negative certificates for two printed lower-index expressions.

For n>=1, binomial(4n,n)>=4**n: choose one element from each of n
disjoint blocks of four. Bound the polynomial by the sum of absolute
coefficients times n**2. The remaining tail is then a rational bound.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

def main():
    rows=[];N=128;r=F(9,32)
    tail_n2=r**N*(F(N*N)/(1-r)+2*N*r/(1-r)**2+r*(1+r)/(1-r)**3)
    for number,coeff,constant,multiplier in [(34,[5692,6335,-5415],324,288),(35,[7517,1145,18050],7587,1008)]:
        total=sum((F(9,8)**n*sum(c*n**i for i,c in enumerate(coeff))/comb(4*n,n) for n in range(N)),F(0))
        bound=sum(abs(c) for c in coeff)*tail_n2
        # If the printed identity held, pi=(S+576 log(2)-constant)/(multiplier sqrt(3)).
        # With log(2)>0 and sqrt(3)<2 this is strictly greater than this rational.
        lower=(total-bound-constant)/(2*multiplier)
        assert lower>4
        rows.append(dict(source='S02',formula_number=number,terms=N,exact_lower_bound_exceeds_four=True,conservative_lower_bound_integer=lower.numerator//lower.denominator,tail_bound_upper_scientific=f'{float(bound):.5e}',certificate='Exact Fraction arithmetic; binomial(4n,n)>=4^n; polynomial absolute coefficient bound; sum of n^2 r^n; 0<log(2), sqrt(3)<2, pi<4.',printed_index=0,candidate_repaired_index=1))
    path=Path(__file__).resolve().parent/'results'/'source_expression_audit.json'
    path.write_text(json.dumps(dict(rows=rows,conclusion='The two expressions with their printed n=0 index cannot equal pi. This certificate does not by itself prove their proposed n=1 repairs.'),indent=2))
    print('Two exact negative certificates passed.')

if __name__=='__main__':main()
