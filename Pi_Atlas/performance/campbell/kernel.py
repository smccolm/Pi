"""Finite Campbell sums; all value-dependent arithmetic starts after the clock."""
import ctypes as C
import math
from pathlib import Path
import sys
from time import perf_counter

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
import native
from flint import arb,ctx
from formula import coefficients, parameters, direct

RATE=153.87322225539356
lib=C.CDLL(str(ROOT/'campbell.dll'))
lib.campbell_init.argtypes=[native.V]*2+[native.S]*5
lib.campbell_init.restype=native.V
lib.campbell_clear.argtypes=[native.V]
lib.campbell_clear.restype=None
lib.campbell_extend.argtypes=[native.V,native.S,native.V]
lib.campbell_extend.restype=C.c_int
set_round=native.bind('arb_set_round',[native.V,native.V,native.S])


def precision(n):
    return math.ceil((n*RATE+48)*math.log2(10))


class Prefix:
    def __init__(self,limit,workers,block,groups,balanced=True):
        ctx.threads=workers
        bits=precision(limit)
        with ctx.workprec(bits):
            ratio,self.scale,z=parameters()
            pointers=[native.av(1),native.av(1)]
            try:
                for ptr,v in zip(pointers,(ratio,z)):
                    m,e=v.mid().man_exp()
                    r,s=v.rad().man_exp()
                    fields=' '.join(format(int(x),'x') for x in (m,e,r,s)).encode()
                    if native.load(ptr,fields):
                        raise ArithmeticError('Coefficient transfer failed')
                self.state=lib.campbell_init(*pointers,limit,bits,block,groups,balanced)
                if not self.state:
                    raise ValueError('Unsupported kernel settings')
            finally:
                for ptr in pointers:
                    native.ac(ptr,1)

    def extend(self,n):
        bits=precision(n)
        out=native.av(1)
        try:
            if not lib.campbell_extend(self.state,n,out):
                raise ValueError('Checkpoint outside the planned term range')
            with ctx.workprec(bits):
                set_round(out,out,bits)
                value=self.scale/native.read(out)
                if value.rel_accuracy_bits()<bits-100:
                    raise ArithmeticError('Insufficient finite-sum accuracy')
                return value,n,math.ceil(n*RATE)+48,n
        finally:
            native.ac(out,1)

    def close(self):
        lib.campbell_clear(self.state)


def finite(n,workers=16,block=32,groups=32,method='blocks',profile=None):
    bits=precision(n)
    ctx.threads=workers
    with ctx.workprec(bits):
        start=perf_counter()
        if method=='blocks':
            prefix=Prefix(n,workers,block,groups)
            split=perf_counter()
            try:
                result=prefix.extend(n)
                if profile is not None:
                    profile.update(setup_s=split-start,sum_and_reciprocal_s=perf_counter()-split)
                return result
            finally:
                prefix.close()
        if method!='generic':
            raise ValueError(method)
        a,b,z=coefficients()
        split=perf_counter()
        f=native.sum_fmpq(['1/6','1/2','5/6'],[1,1,1],z,n,bits)
        g=native.sum_fmpq(['7/6','3/2','11/6'],[2,2,1],z,n-1,bits) if n>1 else arb(0)
        total=a*f+b*z*5*g/72
        value=1/total
        if value.rel_accuracy_bits()<bits-100:
            raise ArithmeticError('The evaluated finite sum lost too much working precision')
        if profile is not None:
            profile.update(coefficients_s=split-start,sum_and_reciprocal_s=perf_counter()-split)
        return value,n,math.ceil(n*RATE)+48,n


def checkpoints(ident,plan,mode):
    if ident!='Campbell-13260':
        raise ValueError(ident)
    with ctx.workprec(precision(2)):
        yield direct(2),2,math.ceil(2*RATE)+48,2
    ends=plan['schedule']
    while True:
        state=Prefix(ends[-1],**plan['settings'])
        try:
            for n in ends:
                yield state.extend(n)
        finally:
            state.close()
        ends=[ends[-1]+plan['stride']]
