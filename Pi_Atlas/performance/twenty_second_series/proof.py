"""Enclose pi using FLINT's Chudnovsky sum and exact integer inequalities."""
import ctypes as C
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent
PERF=ROOT.parent
sys.path.insert(0,str(PERF))
import native
from native import V,S,U,bind
from flint import ctx,fmpz


bits_of=bind("fmpz_bits",[V],U)
words_of=bind("fmpz_get_ui_array",[V,S,V])


def export_positive(z):
    count=(bits_of(z)+63)//64
    words=(U*count)()
    words_of(words,count,z)
    return int.from_bytes(words,"little")


def store_bounds(path,values):
    with path.open("wb") as f:
        for lo,hi,e in values:
            size=(hi.bit_length()+7)//8
            f.write(struct.pack("<qQ",e,size))
            f.write(lo.to_bytes(size,"little"))
            f.write(hi.to_bytes(size,"little"))


def load_bounds(path):
    result=[]
    with path.open("rb") as f:
        for _ in range(2):
            e,n=struct.unpack("<qQ",f.read(16))
            raw=f.read(n)
            assert len(raw)==n
            lo=int.from_bytes(raw,"little")
            raw=f.read(n)
            assert len(raw)==n
            result.append((lo,int.from_bytes(raw,"little"),e))
        assert not f.read(1)
    return result


def mul(x,y):
    # Karatsuba above the size at which this Windows build's native
    # convolution needs multi-gigabyte contiguous scratch allocations.
    if not x or not y:
        return 0
    if x<0 or y<0:
        return (-1 if (x<0)!=(y<0) else 1)*mul(abs(x),abs(y))
    if min(x.bit_length(),y.bit_length())<128:
        return x*y
    width=max(x.bit_length(),y.bit_length())
    if width<=700_000_000:
        return int(fmpz(x)*fmpz(y))
    half=(width+1)//2
    mask=(1<<half)-1
    xh,xl=x>>half,x&mask
    yh,yl=y>>half,y&mask
    a=mul(xl,yl)
    b=mul(xh,yh)
    c=mul(xl+xh,yl+yh)-a-b
    return (((b<<half)+c)<<half)+a


def trim(x,e,bits,up):
    cut=max(0,x.bit_length()-bits)
    if not cut:
        return x,e
    return (x>>cut)+int(up),e+cut


def rounded(m,e,r,precision):
    k=max(0,abs(m).bit_length()-precision)
    if not k:
        return m,e,r
    return m>>k,e+k,(r>>k)+2


def ball_mul(a,b,precision):
    x,e,r=a
    y,f,s=b
    return rounded(mul(x,y),e+f,mul(abs(x),s)+mul(abs(y),r)+mul(r,s),precision)


def ball_add(a,b,precision):
    x,e,r=a
    y,f,s=b
    top=max((abs(x)+r).bit_length()+e,(abs(y)+s).bit_length()+f)
    common=max(min(e,f),top-precision)
    def align(m,exp,rad):
        k=common-exp
        if k>0:
            return m>>k,(rad>>k)+2
        return m<<-k,rad<<-k
    x,r=align(x,e,r)
    y,s=align(y,f,s)
    return rounded(x+y,common,r+s,precision)


def bounded_chudnovsky(bits,block_terms=1_000_000):
    # Leaf ranges are exact. Above them, every discarded bit enlarges a
    # signed integer interval, keeping upper-tree products bounded in size.
    lib=C.CDLL(str(PERF/"chudnovsky/chudnovsky.dll"))
    lib.extend.argtypes=[V,S,S,S]
    lib.extend.restype=C.c_int
    lib.release.argtypes=[V]
    lib.release.restype=None
    sign=bind("fmpz_sgn",[V],C.c_int)
    magnitude=bind("fmpz_abs",[V,V])
    terms=math.ceil((bits/math.log2(10)+100)/(3*math.log10(53360)))+5
    done=0
    def split(a,b):
        nonlocal done
        if b-a<=block_terms:
            state=(S*4)(1,1,0,0)
            try:
                assert lib.extend(state,a,b,128)
                def read_z(i):
                    ptr=C.byref(state,i*C.sizeof(S))
                    if sign(ptr)<0:
                        magnitude(ptr,ptr)
                        return -export_positive(ptr)
                    return export_positive(ptr)
                p,q,t=(read_z(i) for i in range(3))
                done+=1
                if done%8==0:
                    print("Certified term ranges through",b,"of",terms,flush=True)
                return (p,0,0),(q,int(state[3]),0),(t,0,0)
            finally:
                lib.release(state)
        mid=(a+b)//2
        p,q,t=split(a,mid)
        u,v,w=split(mid,b)
        precision=bits+80
        return (ball_mul(p,u,precision),ball_mul(q,v,precision),
                ball_add(ball_mul(t,v,precision),ball_mul(p,w,precision),precision))
    p,q,t=split(0,terms)
    # The omitted Chudnovsky terms alternate and decrease. The absolute
    # first omitted term after scaling by q is <= |p|*(A+B*N):
    # |p_N/q_N| < 72/(640320^3/24) and consecutive linear weights grow by <42.
    pm,pe,pr=p
    tail=(abs(pm)+pr)*(13591409+545140134*terms)
    sm,se,sr=ball_add(t,(0,pe,tail),bits+80)
    qm,qe,qr=q
    assert sm>sr and qm>qr
    return ((sm-sr,sm+sr,se),(qm-qr,qm+qr,qe))


def product(x,y,bits,up):
    return trim(mul(x[0],y[0]),x[1]+y[1],bits,up)


def strictly_less(x,y):
    e=min(x[1],y[1])
    return x[0]<<(x[1]-e)<y[0]<<(y[1]-e)


def load_value(path):
    with path.open("rb") as f:
        e,=struct.unpack("<q",f.read(8))
        return int.from_bytes(f.read(),"little",signed=True),e


def crosscheck(exe,digits,folder):
    from series import cutoff,packed,save,sha
    n=math.ceil((digits+150)/math.log10(16))
    path=folder/"crosscheck.bin"
    metadata=folder/"crosscheck.json"
    if metadata.exists():
        data=json.loads(metadata.read_bytes())
        assert data["hex_places"]==n and set(data["formula_sha256"])=={"Ramanujan","Chudnovsky"}
        assert set(data["formula_sha256"].values())=={data["sha256"]}=={sha(path)}
        return n
    hashes={}
    for index,name in ((1,"Ramanujan"),(0,"Chudnovsky")):
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            root=Path(tmp)
            cmd=[exe,"pause:0","skip-warnings","custom","pi",f"-algorithm:{index}",f"-hex:{n}",
                 "-o",tmp,"-od:1","-compress:-1","-verify:0","-mode:ram"]
            with (folder/f"independent-{name.lower()}.log").open("wb") as log:
                subprocess.run(cmd,cwd=root,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,
                               creationflags=subprocess.CREATE_NO_WINDOW,check=True)
            packet=packed(root/f"Pi - Hex - {name} - 0.ycd",0,0,n,n)
            header=struct.pack("<q",cutoff.HEADER.unpack_from(packet)[-1])
            data=memoryview(packet)[cutoff.HEADER.size:]
            h=hashlib.sha256(header)
            h.update(data)
            hashes[name]=h.hexdigest()
            if index==1:
                with path.open("wb") as f:
                    f.write(header)
                    f.write(data)
            del data,packet
    assert set(hashes.values())=={sha(path)}
    save(metadata,dict(hex_places=n,sha256=hashes["Ramanujan"],formula_sha256=hashes))
    return n


def proposed_bounds(value,hex_places):
    x,e=value
    eps_e=2-4*hex_places
    least=min(e,eps_e)
    x=x<<(e-least)
    eps=1<<(eps_e-least)
    return x-eps,x+eps,least


def certify(value,hex_places,series):
    low,high,e=proposed_bounds(value,hex_places)
    (s0,s1,se),(t0,t1,te)=series
    assert 0<s0<=s1 and 0<t0<=t1
    # pi^2 * s^2 = 640320 * (640320/12)^2 * t^2.
    # Permit 4 output ulps, still >130 guard decimal places beyond all scores.
    bits=4*hex_places+160
    coef=640320*53360**2
    for up in (False,True):
        xx=(high if up else low,e)
        ss=(s0 if up else s1,se)
        tt=(t1 if up else t0,te)
        xs=product(xx,ss,bits,not up)
        lhs=product(xs,xs,bits,not up)
        rhs=product(tt,tt,bits,up)
        rhs=(rhs[0]*coef,rhs[1])
        assert strictly_less(rhs,lhs) if up else strictly_less(lhs,rhs)
    return low,high,e


def decimal_score(path,places,pi_bounds):
    lo,hi,e=pi_bounds
    m,me=load_value(path)
    five=int(fmpz(5)**places)
    # Retain just the precision needed at this target before the product.
    n=math.ceil((places+80)*math.log2(10))
    (lo,le),(hi,he)=trim(lo,e,n,False),trim(hi,e,n,True)
    assert le==he
    val=mul(lo,five)
    def shift(x,k):
        return x>>(-k) if k<0 else x<<k
    l=shift(val,places+le)
    h=shift(val+mul(hi-lo,five),places+le)
    assert l==h
    del val
    actual=shift(mul(m,five),places+me)
    diff=abs(actual-l)
    assert diff
    lost=len(str(diff))
    factor=10**lost
    # Comparing remainders avoids a full huge-integer quotient on each pass.
    while (actual%factor)-(l%factor)!=actual-l:
        factor*=10
        lost+=1
    a,b=(x%factor//(factor//10) for x in (actual,l))
    assert a!=b and places>lost
    return dict(matching_digits=places-lost,first_mismatch_position=places-lost+1,
                candidate_digit=a,pi_digit=b,verification_places=places)


def check_small():
    from flint import arb
    with ctx.workprec(3500):
        m=int((arb.pi()*2**2600).floor().unique_fmpz())
    for leaf_size in (3,19,1000):
        certify((m,-2600),650,bounded_chudnovsky(3000,leaf_size))


if __name__=="__main__":
    check_small()
    folder=ROOT/"results"
    settings=json.loads((folder/"crosscheck.json").read_bytes())
    places=settings["hex_places"]
    ctx.threads=16
    cache=folder/"certified-sum.bin"
    values=bounded_chudnovsky(4*places+384)
    store_bounds(cache,values)
    print("Certified Chudnovsky sum enclosed",flush=True)
