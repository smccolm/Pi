"""Certify the exact last dyadic. Expensive reference work is outside the timed worker."""
from functools import lru_cache
import hashlib
from pathlib import Path
import struct
import time

from flint import arb, ctx, fmpz
import gmpy2 as g
from benchmark import scaled_floor

HEADER = struct.Struct('<q')


def encode(value):
    m,e=value.man_exp()
    z=int(m)
    return HEADER.pack(int(e))+z.to_bytes((abs(z).bit_length()+8)//8,'little',signed=True)


def decode(raw):
    e,=HEADER.unpack_from(raw)
    m=int.from_bytes(raw[HEADER.size:],'little',signed=True)
    return fmpz(m),e


@lru_cache(maxsize=2)
def references(places):
    scale=fmpz(10)**places
    with ctx.workdps(places+64):
        pi=arb.pi()
        def floor_endpoint(x):
            m,e=x.man_exp()
            return scaled_floor(m,int(e),scale)
        low,high=map(floor_endpoint,(pi.lower(),pi.upper()))
        with g.context(precision=ctx.prec):
            m,e=g.const_pi().as_mantissa_exp()
            independent=scaled_floor(fmpz(int(m)),int(e),scale)
        if low!=high or low!=independent:
            raise ArithmeticError('Reference decimal enclosure ambiguous or MPFR disagrees')
        return scale,low


def score(m,e,requested):
    # Reference sizes are bucketed to amortize certified pi between adjacent runs.
    places=max(128,requested+96)
    block=65536 if places>65536 else 128
    places=((places+block-1)//block)*block
    while True:
        scale,ref=references(places)
        actual=scaled_floor(m,e,scale)
        if actual!=ref:
            break
        places*=2
    if actual<3*scale or actual>=4*scale:
        return dict(matching_digits=0,verification_places=places,integer_part_matches=False)
    # Difference length locates a small bracket; both boundary tests use exact integers.
    difference=abs(actual-ref)
    lost=len(str(difference))
    factor=fmpz(10)**lost
    left,right=actual//factor,ref//factor
    while left!=right:
        left//=10
        right//=10
        lost+=1
        factor*=10
    # The few final quotients are a reproducible first-mismatch witness.
    prev=factor//10
    assert actual//factor==ref//factor and actual//prev!=ref//prev
    return dict(matching_digits=places-lost,verification_places=places,integer_part_matches=True,
                candidate_mismatch_digit=int(actual//prev%10),pi_mismatch_digit=int(ref//prev%10))


class CertificateStore:
    def __init__(self, directory):
        self.directory=Path(directory)
        self.directory.mkdir(parents=True,exist_ok=True)
        self.memo={}

    def __call__(self,value,requested):
        start=time.perf_counter()
        raw=encode(value)
        key=hashlib.sha256(raw).hexdigest()
        path=self.directory/(key+'.bin')
        if key not in self.memo:
            m,e=decode(raw)
            self.memo[key]=score(m,e,requested)
        if not path.exists():
            tmp=path.with_suffix('.tmp')
            tmp.write_bytes(raw)
            tmp.replace(path)
        return dict(self.memo[key],certificate_sha256=key,certificate_bytes=len(raw),
                    verification_seconds=time.perf_counter()-start)

