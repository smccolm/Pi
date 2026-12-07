"""Compare two Atlas formulas on Zen 4 using the existing ten-second controller."""
import argparse
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import traceback
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
PERF = ROOT.parent
sys.path[:0] = [str(PERF/"campbell_zen4"),str(PERF)]
from kizuna import EXE, contain_children, read_packed
from expression import div, linear, mul, shift, unary
from run import BUDGET, save, sha, scratch_space
from ten_verify import encode
import cutoff
from flint import arb, ctx
sys.path.append(str(PERF/"campbell_profile"))
from campbell_profile.engine import packed

RAM = "PI-HYP-017"
AGM = "PI-ITR-002"
TITLE = {RAM:"Ramanujan (1910)",AGM:"Atlas Gauss-Legendre finite iteration"}
SHORT = {RAM:"Ramanujan",AGM:"AtlasGL"}
RAM_FILE = EXE.parent.parent/"Custom Formulas"/"Pi - Ramanujan.cfg"


def agm_body(updates):
    # P=a^2, Q=b^2. The difference term uses (a-b)^2=P+Q-2*sqrt(PQ).
    # Keep the denominator as a single weighted linear combination.
    defs = []
    def var(key,expr):
        defs.append(f"{{{key} : {expr}}}")
        return f'"{key}"'
    p,q = 1,shift(1,-1)
    denominator = [(1,1)]
    for k in range(updates+1):
        g = var(f"g{k}",unary("Sqrt",mul(p,q)))
        numerator = linear((1,p),(1,q),(2,g))
        if k==updates:
            break
        weight = 1 << k
        denominator.extend([(-weight,p),(-weight,q),(2*weight,g)])
        p,q = var(f"p{k+1}",shift(numerator,-2)),g
    value = div(numerator,linear(*denominator))
    return (f'{{NameShort : "Pi" NameLong : "Pi" AlgorithmShort : "{SHORT[AGM]}" '
            f'AlgorithmLong : "{TITLE[AGM]}" Formula : {{Scope : {{Locals : [\n'
            +"\n".join(defs)+f"\n] Formula : {value}"+"}}}\n")


def evaluate(ident,places,stage,log,updates=None,publish=None):
    stage.mkdir()
    if ident==AGM:
        if updates is None:
            updates = max(1,math.ceil(math.log2((places*math.log10(16)+32)/2.60)))
        cfg = stage/"gauss.cfg"
        cfg.write_text(agm_body(updates),encoding="ascii")
    else:
        cfg = RAM_FILE
    command = [str(EXE),"pause:0","skip-warnings","custom","custom:"+str(cfg),f"-hex:{places}",
               "-o",str(stage),"-od:1","-compress:-1","-verify:0","-mode:ram"]
    ycd = stage/f"Pi - Hex - {SHORT[ident]} - 0.ycd"
    with log.open("wb") as out, subprocess.Popen(command,cwd=stage,stdout=out,stderr=subprocess.STDOUT,
                stdin=subprocess.DEVNULL,creationflags=subprocess.CREATE_NO_WINDOW) as proc:
        try:
            while proc.poll() is None:
                if ycd.exists() and b"Base Converting:" in log.read_bytes():
                    break
                time.sleep(.01)
            trace = log.read_bytes()
            if not ycd.is_file() or b"Algorithm:  "+TITLE[ident].encode() not in trace:
                raise RuntimeError(trace[-2200:].decode("ascii","replace"))
            if ident==RAM:
                series = re.findall(rb"Series CommonP2B3\.\.\.\s*([\d,]+) terms",trace)
                if len(series)!=1:
                    raise ValueError("Missing Ramanujan binary-splitting term count: "+str(trace[-1800:]))
                steps = int(series[0].replace(b",",b""))
            else:
                steps = updates
            digits = math.ceil(places*math.log10(16))
            if publish:
                publish(packed(ycd,steps,digits,places,places))
                return
            m,e = read_packed(ycd,places)
            with ctx.workprec(max(128,4*places+100)):
                value = arb((m,e))
                assert value.is_exact()
            return value,steps,digits,places
        finally:
            if proc.poll() is None:
                proc.terminate()


def packet_worker(conn,ident,plan,mode,checkpoint_fn=None):
    try:
        import native
        native.self_check()
        conn.send(("ready",os.getpid()))
        start = conn.recv()
        delay = (start-time.perf_counter_ns())/1e9
        if delay>0:
            time.sleep(delay)
        while time.perf_counter_ns()<start:
            pass
        job = contain_children()
        i = 0
        while job:
            schedule = plan["schedule"]
            n = schedule[i] if i<len(schedule) else schedule[-1]+(i-len(schedule)+1)*plan["stride"]
            root = Path(plan["scratch"])
            evaluate(ident,n,root/str(i),root/f"{i}.log",publish=conn.send_bytes)
            i += 1
    except (BrokenPipeError,EOFError):
        pass
    except Exception:
        conn.send_bytes(b"ERROR "+traceback.format_exc().encode("utf8"))
    finally:
        conn.close()


def check():
    text = RAM_FILE.read_text()
    poly = {s:[int(x) for x in a.split()] for s,a in re.findall(r"Polynomial([PQR]) : \[([^\]]+)\]",text)}
    assert poly["R"]==[-3,22,-48,32] and poly["Q"]==[0,0,0,32*99**4]
    assert poly["P"]==[1103*x+26390*y for x,y in zip(poly["R"]+[0],[0]+poly["R"])]
    for prefix in ("CoefficientD : 9801","CoefficientQ : 1103","CoefficientP : 1","Power : -1","Invsqrt : 8"):
        assert prefix in text
    with scratch_space(ROOT) as tmp, ctx.workdps(190):
        root = Path(tmp)
        for n in (1,3,5):
            value,*_ = evaluate(AGM,120,root/f"a{n}",root/f"a{n}.log",n)
            a,b,t = arb(1),1/arb(2).sqrt(),arb(1)/4
            for j in range(n):
                new = (a+b)/2
                t -= 2**j*(a-new)**2
                a,b = new,(a*b).sqrt()
            reference = (a+b)**2/(4*t)
            assert abs(value-reference)<arb(2)**-480 and abs(value-arb.pi())>arb(2)**-480
        value,*_ = evaluate(RAM,120,root/"r",root/"r.log")
        total,term = Fraction(0),Fraction(1)
        for k in range(26):
            total += term*(1103+26390*k)
            term *= Fraction((2*k+1)*(4*k+1)*(4*k+3),32*99**4*(k+1)**3)
        reference = 9801/(arb(8).sqrt()*(arb(total.numerator)/total.denominator))
        assert abs(value-reference)<arb(2)**-480
    print("Formula checks passed",flush=True)


def run(ident,target,repeats,folder):
    out = ROOT/folder/ident
    out.mkdir(parents=True,exist_ok=True)
    cfg = dict(id=ident,target_hex_places=target,solver_sha256=sha(EXE),runner_sha256=sha(Path(__file__)),
               formula_sha256=sha(RAM_FILE) if ident==RAM else hashlib.sha256(agm_body(
                     math.ceil(math.log2((target*math.log10(16)+32)/2.60))).encode()).hexdigest(),
               budget_ns=BUDGET,repeats=repeats,baseline_sha256=sha(PERF/"ten_second_results"/(ident+".json")))
    config_path=out/"config.json"
    if config_path.exists() and json.loads(config_path.read_bytes())!=cfg:
        raise ValueError("Different settings already present")
    save(config_path,cfg)
    plan = dict(backend="native",implementation=TITLE[ident]+" on Zen 4 Kizuna",workers=32,
                schedule=[300000,target],stride=max(1000,target//6))
    def retain(value,digits):
        raw = encode(value)
        key = hashlib.sha256(raw).hexdigest()
        file = out/(key+".bin")
        if not file.exists():
            file.write_bytes(raw)
        return dict(certificate_sha256=key)
    for trial in range(1,repeats+1):
        file = out/f"trial-{trial:02d}.json"
        if file.exists():
            continue
        with scratch_space(out) as tmp, patch.object(cutoff,"worker",packet_worker):
            stamp=datetime.now(timezone.utc).isoformat()
            row=cutoff.timed(ident,dict(plan,scratch=tmp),"fresh targets",BUDGET,verifier=retain)
            assert row["deadline_qpc_ns"]-row["window_start_qpc_ns"]==BUDGET<=row["kill_requested_ns"]
            assert row["observed_exit_code"]==-15 and all(c["received_ns"]<=BUDGET for c in row["checkpoints"])
            row.pop("cpu_seconds")
            row.pop("average_cpu_cores")
            row.update(trial=trial,started_utc=stamp)
            for j,record in enumerate(row["checkpoints"]):
                shutil.copyfile(Path(tmp)/f"{j}.log",out/f"trial-{trial:02d}-{j}.log")
                if ident==AGM:
                    cfgfile=out/f'gauss-{record["steps"]}.cfg'
                    shutil.copyfile(Path(tmp)/str(j)/"gauss.cfg",cfgfile)
            save(file,row)
        print(ident,trial,row.get("work"),(row.get("last_report_ns") or 0)/1e9,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("action",choices=("check","probe","run"))
    parser.add_argument("id",nargs="?",choices=(RAM,AGM))
    parser.add_argument("target",nargs="?",type=int)
    parser.add_argument("--repeats",type=int,default=10)
    parser.add_argument("--folder",default="results")
    args=parser.parse_args()
    if args.action=="check":
        check()
    elif args.action=="probe":
        with scratch_space(ROOT) as tmp:
            root=Path(tmp)
            start=time.perf_counter()
            value,n,d,_=evaluate(args.id,args.target,root/"work",root/"probe.log")
            print(args.id,args.target,n,d,time.perf_counter()-start,flush=True)
    else:
        run(args.id,args.target,args.repeats,args.folder)
