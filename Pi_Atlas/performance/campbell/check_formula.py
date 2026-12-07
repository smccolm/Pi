"""Check the stable coefficient formulas and parallel finite sums independently."""
from flint import arb,ctx
from formula import T,coefficients
from kernel import Prefix,finite


def paper_coefficients():
    # Literal real-root construction from Campbell (12)–(15).
    r=arb(3315).sqrt()
    l=(1+arb(5).sqrt())**12*(4+arb(17).sqrt())**3*(8+arb(65).sqrt())**3*(15+arb(221).sqrt())**3/32768
    j=-64*l**2/((l**2-1)*(9*l**2-1)**3)
    v=((j-1)/j).sqrt()
    x=(2-3*((-1/j).root(3))**2/(v-1).root(3)+3*((1-v)/j).root(3))/8
    k=((1-(1-x).sqrt())/2).sqrt()
    u=(1-k*k).sqrt()
    k1=(1-u)/(1+u)
    y=4*(k1**2-k1**4)
    t=sum(arb(n)*arb(disc).sqrt()/d for (n,d),disc in zip(T,[1,5,17,85,13,65,221,1105]))
    h=1-4*x
    alpha=(r*(1-j).sqrt()*(1-t)*h*h.sqrt()/3-(4*x-1+(1-x).sqrt())*r)/(2*h)
    alpha1=(4*alpha-2*r*k*k)/(1+u)**2
    h=1-4*y
    a=(2*h*alpha1+(4*y-1+(1-y).sqrt())*2*r)/(2*h*h.sqrt())
    b=(8*y+1)*(1-y).sqrt()*2*r/(h*h.sqrt())
    return a,b,-27*y/h**3


def check():
    with ctx.workdps(11000):
        a,b,z=paper_coefficients()
        for stable,paper in zip(coefficients(),(a,b,z)):
            assert paper.rel_accuracy_bits()>34000 and stable.overlaps(paper)
        assert abs(-(-z).log()/arb(10).log()-arb('153.87322225539356'))<arb('1e-13')
        references={}
        term=arb(1)
        total=arb(0)
        for i in range(66):
            total+=term*(a+b*i)
            if i+1 in (1,2,3,7,17,31,33,65,66):
                references[i+1]=1/total
            if i in (0,1):
                # The one-term absolute error is about 1.0737e-153, but
                # ...463400... and ...463399... first differ at place 151.
                places=(150,306)[i]
                scale=10**places
                ref=1/arb.pi()
                assert (ref*scale).floor()==(total*scale).floor()
                assert (ref*(scale*10)).floor()!=(total*(scale*10)).floor()
                if i==0:
                    assert arb('1.0736')<abs(total-ref)*10**153<arb('1.0738')
            k=i+1
            term=term*z*(6*k-5)*(2*k-1)*(6*k-1)/(72*k**3)
        for w,bsize,groups in ((1,1,1),(8,7,5),(32,12,64)):
            prefix=Prefix(66,w,bsize,groups)
            try:
                for n,ref in references.items():
                    assert prefix.extend(n)[0].overlaps(ref),(n,w,bsize,groups)
            finally:
                prefix.close()
        for n in references:
            assert finite(n,method='generic')[0].overlaps(references[n])
    print('Paper coefficients, 150/306 reciprocal-pi prefix digits, and 36 finite results verified.')


if __name__=='__main__':
    check()
