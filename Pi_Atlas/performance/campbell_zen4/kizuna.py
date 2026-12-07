"""Compile the specialized elliptic recurrence for the Kizuna arithmetic engine."""
import json
import math
from array import array as word_array
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from special import HERE, BASES, RATE, radical_data, tail
from special import common
from field import cubic_coefficients
from coretrace import CoreTrace
sys.path.insert(0, str(HERE.parent / "campbell_y"))
from expression import unary, array, linear, mul, div, power, shift, dot, integer
from solver import EXE, contain_children
from flint import arb, ctx


def program(n, optimized=True, squared=True):
    ops = []
    def var(name, expr):
        ops.append(f"{{{name} : {expr}}}")
        return f'"{name}"'
    sqrt = lambda a: unary("Sqrt", a)
    square = lambda a: unary("Square", a)
    plus = lambda a,b: linear((1,a),(1,b))
    minus = lambda a,b: linear((1,a),(-1,b))
    if optimized:
        roots_by_base = {k:var(f"r{k}",sqrt(k)) for k in (5,13,17)}
        for a,b in ((5,17),(5,13),(13,17),(65,17)):
            roots_by_base[a*b] = var(f"r{a*b}",mul(roots_by_base[a],roots_by_base[b]))
        roots = [1] + [roots_by_base[k] for k in BASES[1:]]
    else:
        roots = [1] + [var(f"r{k}", sqrt(k)) for k in BASES[1:]]
    weights = radical_data()
    if optimized:
        weights[0] = common(cubic_coefficients())
    def rational(cs,den):
        value = dot(cs,roots)
        if not optimized:
            return div(value,integer(den))
        from flint import fmpz
        words = [1]
        for factor,exponent in fmpz(den).factor():
            for _ in range(exponent):
                if words[-1]*factor >= 1 << 61:
                    words.append(1)
                words[-1] *= int(factor)
        for word in words:
            value = div(value,word)
        return value
    seed,t = [var(key,rational(cs,den)) for key,(cs,den) in zip(("Seed","T"),weights)]
    if optimized:
        v = var("cv",array("InvNthRoot",3,seed))
        sq = var("delta2",square(minus(v,1)))
        x = var("x",shift(div(sq,linear((1,sq),(3,v))),-2))
    else:
        v = var("cv", array("InvNthRoot", 3, linear((1,1),(-2,seed),(2,sqrt(mul(seed,minus(seed,1)))))))
        x = var("x", div(linear((-1,seed)),power(linear((1,1),(1,v),(1,unary("Reciprocal",v))),3)))
    sx = var("sx",sqrt(minus(1,x)))
    if not optimized or not squared:
        k = var("k",shift(minus(1,sx),-1))
    if not optimized:
        alpha = var("alpha", div(linear((1,div(mul(linear((1,1),(8,x)),sx,minus(1,t)),3)),
                                        (-4,x),(1,mul(linear((1,1),(4,x)),k))),
                                 linear((2,1),(-8,x))))
    # c_1 < 2^-250. The mean after the last arithmetic update has
    # error < 2*c_next, and each later difference is bounded by its predecessor squared.
    target_bits = math.ceil((n*RATE+60)*math.log2(10))
    count = max(1, math.ceil(math.log2((target_bits+32)/245)))
    sigma = []
    if squared:
        # P=A^2, Q=B^2, G=AB. The correction c_(i+1)^2 equals
        # P_next-G, so no separate full-precision correction squaring is needed.
        p,q = 1, shift(plus(1,sx),-1)
        for i in range(count-1):
            g = var(f"g{i}",sqrt(mul(p,q)))
            p = var(f"p{i}",shift(linear((1,p),(1,q),(2,g)),-2))
            q = g
            sigma.extend([(1 << i,p),(-(1 << i),q)])
        mean2 = shift(plus(p,q),-1)
    else:
        a, b = 1, var("b0",sqrt(minus(1,k)))
        for i in range(count):
            c = minus(a,b)
            sigma.append((1,shift(square(c),i-2)))
            mid = var(f"a{i+1}",shift(plus(a,b),-1))
            if i+1 < count:
                b = var(f"b{i+1}",sqrt(mul(a,b)))
            a = mid
        mean2 = square(a)
    c_m,c_e = tail(n).mid().man_exp()
    correction = shift(integer(int(c_m)),int(c_e))
    # N-term denominator, rescaled by mean^2 to save a large division.
    if optimized:
        h = var("h",linear((1,1),(-4,x)))
        a2 = var("scaledmean2",linear((12,mul(h,mean2))))
        total = mul(sqrt(3315),linear((1,mul(h,linear((3,1),(-1,sx),*((-12*w,s) for w,s in sigma)))),
                                      (-2,mul(linear((1,1),(8,x)),sx,t))))
    else:
        a2 = var("mean2",mean2)
        total = mul(sqrt(3315),linear((1,alpha),*((-w,x) for w,x in sigma)))
    value = div(a2,minus(total,mul(a2,correction)))
    body = "\n".join(ops)
    return (f'{{NameShort : "Pi" NameLong : "Pi" AlgorithmShort : "Campbell13260" '
            f'AlgorithmLong : "Campbell 13260 elliptic finite sum"\n'
            f'Formula : {{Scope : {{Locals : [\n{body}\n] Formula : {value}}}}}}}\n'),count


def read_packed(path, places):
    with path.open("rb") as f:
        header = f.read(1024).split(b"\0",1)[0]
        fields = dict(line.split(b":\t",1) for line in header.splitlines() if b":\t" in line)
        if (not header.endswith(b"EndHeader\r\n\r\n") or fields[b"Base"] != b"16"
                or fields[b"FileVersion"] != b"1.1.0" or int(fields[b"Blocksize"]) != places
                or fields[b"BlockID"] != b"0" or not fields[b"FirstDigits"].startswith(b"3.")):
            raise ValueError("Unexpected y-cruncher packed-digit header")
        f.seek(len(header)+1)
        words = word_array("Q")
        words.fromfile(f,(places+15)//16)
    prefix = "".join(f"{w:016x}" for w in words[:4]).encode()
    if not prefix.startswith(fields[b"FirstDigits"][2:].lower()):
        raise ValueError("Packed prefix disagrees with header")
    if places%16:
        # The last storage word can include digits beyond the block's declared
        # length. Discard them, independent of their on-disk value.
        words[-1] &= (1 << 64) - (1 << (4*(16-places%16)))
    exponent = -64*len(words)
    words.reverse()
    words.append(3)
    return int.from_bytes(words,"little"),exponent


def evaluate(n, folder, log, smt, optimized=True, trace=False, squared=True, early=True, tasks=0):
    folder.mkdir()
    digits = math.ceil(n*RATE)+48
    # A generous external guard covers the cancellation in the radical J expansion.
    places = math.ceil((digits+120)/math.log10(16))
    cfg = folder / "campbell.cfg"
    body,count = program(n,optimized,squared)
    cfg.write_text(body, encoding="ascii")
    cmd = [str(EXE), "pause:0", "skip-warnings", "custom", "custom:"+str(cfg),
           f"-hex:{places}", "-o", str(folder), "-od:1", "-compress:-1", "-verify:0", "-mode:ram"]
    if not smt:
        cmd.append("-noSMT")
    if tasks:
        cmd.append(f"-TD:{tasks}")
    filename = folder / "Pi - Hex - Campbell13260 - 0.ycd"
    obtained = False
    with log.open("wb") as f:
        with subprocess.Popen(cmd, cwd=folder, stdin=subprocess.DEVNULL, stdout=f, stderr=subprocess.STDOUT,
                              creationflags=subprocess.CREATE_NO_WINDOW) as proc:
            if trace or early:
                audit = CoreTrace(proc.pid,smt) if trace else None
                try:
                    while proc.poll() is None:
                        if audit:
                            audit.sample()
                        if early and filename.exists():
                            with log.open("rb") as reader:
                                reader.seek(max(0,log.stat().st_size-8192))
                                after_hex = b"Base Converting:" in reader.read()
                            if after_hex:
                                # The hexadecimal writer has returned. Consume the complete
                                # checkpoint before abandoning optional decimal formatting.
                                z,exponent = read_packed(filename,places)
                                obtained = True
                                if proc.poll() is None:
                                    proc.terminate()
                                break
                        time.sleep(.05)
                finally:
                    if audit:
                        log.with_suffix(".cores.json").write_text(json.dumps(audit.close()),encoding="ascii")
            else:
                proc.wait()
    if not obtained:
        if proc.returncode or not filename.exists():
            raise RuntimeError(log.read_bytes()[-1800:].decode("ascii","replace"))
        z,exponent = read_packed(filename,places)
    # Discard printout guard bits before publication. The nominal tail
    # correction has sufficient absolute accuracy for the retained precision.
    with ctx.workdps(digits):
        result = arb((z,exponent)).mid()
    return result,n,digits,count


if __name__ == "__main__":
    import argparse
    from formula import direct
    p = argparse.ArgumentParser()
    p.add_argument("terms",type=int,nargs="+")
    p.add_argument("--smt",action="store_true")
    p.add_argument("--check",action="store_true")
    p.add_argument("--original",action="store_true")
    p.add_argument("--trace",action="store_true")
    p.add_argument("--unsquared",action="store_true")
    args = p.parse_args()
    for n in args.terms:
        with tempfile.TemporaryDirectory(dir=HERE) as tmp:
            root = Path(tmp)
            start = time.perf_counter()
            v,_,d,k = evaluate(n,root/"stage",root/"log",args.smt,not args.original,args.trace,not args.unsquared)
            s = time.perf_counter()-start
            if args.trace:
                print((root/"log.cores.json").read_text(),flush=True)
            if args.check:
                with ctx.workdps(d+64):
                    ref = direct(n)
                    assert abs(v-ref) < arb(10)**(2-d), (n, v-ref)
                    assert abs(v-arb.pi()) > arb(10)**(10-d)
            print(n,k,round(s,4), [line.decode().strip() for line in (root/"log").read_bytes().splitlines()
                  if b"CPU Utilization:" in line or b"Multi-Threading:" in line][:3],flush=True)
