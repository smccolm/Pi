"""Native finite prefix, binary export, and hard-stop checkpoint adapter."""
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from flint import arb,ctx
import native

DIGITS_PER_TERM=3*math.log10(53360)
lib=C.CDLL(str(HERE/'chudnovsky.dll'))
word=C.c_int64
ptr=C.c_void_p
lib.extend.argtypes=[ptr,word,word,word]
lib.extend.restype=C.c_int
lib.make_scale.argtypes=[ptr,word]
lib.make_scale.restype=None
lib.finish.argtypes=[ptr,ptr,ptr,word]
lib.finish.restype=None
lib.release.argtypes=[ptr]
lib.release.restype=None
midptr=native.bind('arb_mid_ptr',[ptr],ptr)
mant_exp=native.bind('arf_get_fmpz_2exp',[ptr,ptr,ptr])
size_bits=native.bind('fmpz_bits',[ptr],C.c_uint64)
get_words=native.bind('fmpz_get_ui_array',[ptr,word,ptr])
get_si=native.bind('fmpz_get_si',[ptr],word)


class Prefix:
    def __init__(self,workers,cancel):
        ctx.threads=workers
        self.state=(word*4)()
        self.n=0
        self.cancel=cancel
        self.scale=native.av(1)
        self.pool=ThreadPoolExecutor(max_workers=1)
        self.future=None

    def extend(self,n):
        if self.future is not None:
            self.future.result()
        self.digits=math.ceil(n*DIGITS_PER_TERM)+24
        self.bits=math.ceil(self.digits*math.log2(10))+24
        if n>10000:
            self.future=self.pool.submit(lib.make_scale,self.scale,self.bits)
        else:
            lib.make_scale(self.scale,self.bits)
        if not lib.extend(self.state,self.n,n,self.cancel):
            raise ValueError(f'Invalid term range [{self.n}, {n})')
        self.n=n

    def value(self):
        if self.future is not None:
            self.future.result()
        bits=self.bits
        result=native.av(1)
        mantissa,exponent=word(),word()
        try:
            lib.finish(self.state,result,self.scale,bits)
            mant_exp(C.byref(mantissa),C.byref(exponent),midptr(result))
            count=(size_bits(C.byref(mantissa))+63)//64
            limbs=(C.c_uint64*count)()
            get_words(limbs,count,C.byref(mantissa))
            with ctx.workprec(bits+8):
                value=arb((int.from_bytes(limbs,'little'),get_si(C.byref(exponent))))
            return value,self.n,self.digits,self.n
        finally:
            native.zclear(C.byref(mantissa)); native.zclear(C.byref(exponent))
            native.ac(result,1)

    def close(self):
        self.pool.shutdown()
        native.ac(self.scale,1)
        lib.release(self.state)


def checkpoints(ident,plan,mode):
    if ident!='PI-HYP-018':
        raise ValueError(ident)
    prefix=Prefix(plan['workers'],plan['cancel'])
    try:
        for n in plan['schedule']:
            prefix.extend(n)
            yield prefix.value()
        while True:
            prefix.extend(prefix.n+plan['stride'])
            yield prefix.value()
    finally:
        prefix.close()
