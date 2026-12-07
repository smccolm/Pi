"""Finite-series FLINT kernels. No infinite special function or pi call here.

The bundled Python-FLINT 0.9 wheel exposes FLINT 3.6's C ABI. Calls use
allocated opaque objects; the four leading fmpz_poly fields of hypgeom_struct
are the documented legacy layout. A mandatory startup self-check tests it.
"""
import ctypes as C
import os
from pathlib import Path
from fractions import Fraction
import flint
from flint import arb, ctx

S=C.c_ssize_t; U=C.c_size_t; V=C.c_void_p
base=Path(flint.__file__).parent.parent
paths=list((base/'python_flint.libs').glob('*flint*'))+list((base/'flint.libs').glob('*flint*'))
DLL_DIRECTORIES=[]
if os.name=='nt':
    for d in [base/'python_flint.libs',base/'flint.libs',base/'flint']:
        if d.exists():DLL_DIRECTORIES.append(os.add_dll_directory(str(d)))
    paths+=list((base/'flint').glob('*flint*.dll'))
if not paths:raise RuntimeError('Cannot locate the native FLINT library in the python-flint wheel.')
lib=C.CDLL(str(paths[0]))
def bind(name, args, result=None):
    f=getattr(lib,name);f.argtypes=args;f.restype=result;return f
av=bind('_arb_vec_init',[S],V);ac=bind('_arb_vec_clear',[V,S])
qv=bind('_fmpq_vec_init',[S],V);qc=bind('_fmpq_vec_clear',[V,S])
qset=bind('fmpq_set_si',[V,S,U])
aset=bind('arb_set_str',[V,C.c_char_p,S],C.c_int)
dump=bind('arb_dump_str',[V],V);load=bind('arb_load_str',[V,C.c_char_p],C.c_int)
free=bind('flint_free',[V])
adiv=bind('arb_div',[V,V,V,S])
finite=bind('arb_hypgeom_sum_fmpq_arb',[V,V,S,V,S,V,C.c_int,S,S])
hinit=bind('hypgeom_init',[V]);hclear=bind('hypgeom_clear',[V])
hsum=bind('arb_hypgeom_sum',[V,V,V,S,S])
zinit=bind('fmpz_init',[V]);zclear=bind('fmpz_clear',[V])
zset=bind('fmpz_set_str',[V,C.c_char_p,C.c_int],C.c_int)
pset=bind('fmpz_poly_set_coeff_fmpz',[V,S,V])

def read(p):
    # FLINT's lossless binary-ball interchange uses four hexadecimal integers.
    out=dump(p)
    try:
        m,e,r,s=(int(x,16) for x in C.string_at(out).split())
        if (not m and e) or (not r and s):
            raise ArithmeticError('Nonfinite native enclosure')
        return arb((m,e),(r,s))
    finally:free(out)

def sum_fmpq(a,b,z,n,bits):
    """sum k=0..n-1 prod(a)_k/prod(b)_k * z^k; no implicit k!."""
    if n<=0:return arb(0)
    aa=qv(len(a));bb=qv(len(b));zz=av(1);rr=av(1)
    try:
        for ptr,values in [(aa,a),(bb,b)]:
            for j,x in enumerate(values):
                x=Fraction(x);qset(ptr+j*2*C.sizeof(S),x.numerator,x.denominator)
        m,e=z.mid().man_exp();r,s=z.rad().man_exp()
        text=' '.join(format(int(x),'x') for x in (m,e,r,s)).encode('ascii')
        if load(zz,text):raise ValueError('FLINT rejected the argument')
        finite(rr,aa,len(a),bb,len(b),zz,0,n,bits)
        return read(rr)
    finally:qc(aa,len(a));qc(bb,len(b));ac(zz,1);ac(rr,1)

def sum_poly(polys,n,bits):
    """T(k)=A(k)/B(k) product(j=1..k,P(j)/Q(j)); integer polynomials."""
    h=C.create_string_buffer(512);hinit(h)
    z=C.create_string_buffer(C.sizeof(S));zinit(z)
    p=av(1);q=av(1);out=av(1)
    try:
        for i,coeffs in enumerate(polys):
            pp=C.addressof(h)+i*3*C.sizeof(S)
            for j,c in enumerate(coeffs):
                if zset(z,str(c).encode(),10):raise ValueError('Invalid integer coefficient')
                pset(pp,j,z)
        hsum(p,q,h,n,bits);adiv(out,p,q,bits)
        return read(out)
    finally:hclear(h);zclear(z);ac(p,1);ac(q,1);ac(out,1)

def self_check():
    if C.sizeof(S)!=8:raise RuntimeError('This bridge requires a 64-bit Python build.')
    if not str(flint.__FLINT_VERSION__).startswith('3.6.'):
        raise RuntimeError('Install python-flint==0.9.0 (FLINT 3.6) for this tested bridge.')
    with ctx.workdps(60):
        a=sum_fmpq(['1/2'],['3/2'],arb('-1/4'),5,ctx.prec)
        b=sum((arb(-1)/4)**k/(2*k+1) for k in range(5))
        c=sum_poly([[1],[1,2],[-1],[1]],5,ctx.prec)
        d=sum(arb((-1)**k)/(2*k+1) for k in range(5))
        if not a.overlaps(b) or not c.overlaps(d):raise RuntimeError('Native FLINT bridge self-check failed.')

if __name__=='__main__':self_check();print('Native FLINT finite kernels passed.')
