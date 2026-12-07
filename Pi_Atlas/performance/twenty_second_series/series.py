"""Twenty-second Zen 4 series benchmarks using the Atlas complete-packet cutoff."""
import argparse
from datetime import datetime, timezone
from fractions import Fraction
from functools import partial
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import time
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
PERF = ROOT.parent
sys.path.insert(0,str(PERF/"formula_probes"))
import bench as probes
from bench import EXE, cutoff, packed, save, scratch_space, sha
import deadline
from flint import arb, ctx, fmpz_poly

IDS = ("PI-HYP-017","PI-HYP-018","PI-HYP-012")
WINDOW = 20_000_000_000
MODES = {"all":[], "physical":["-noSMT","-TD:24","-PF:taskqueue","-MA:malloc"]}
SERIES_COUNT = re.compile(rb"Series CommonP2B3\.\.\.\s*([\d,]+) terms")
SEED = 300_000
ENGINE_CONFIG = PERF/"chudnovsky/y-results/configuration.json"


def eq39_config(grouped):
    # h_n / h_(n-1) = R(n)/Q(n). After the constant term,
    # a paired leaf contributes the original terms 2k-1 and 2k.
    k = fmpz_poly([0,1])
    def r(x): return (2*x-1)*(4*x-1)*(4*x-3)
    def q(x): return -32*882**2*x**3
    def weight(x): return 1123+21460*x
    if grouped:
        odd, even = 2*k-1, 2*k
        rr, qq = r(odd)*r(even), q(odd)*q(even)
        pp = r(odd)*(weight(odd)*q(even)+weight(even)*r(even))
    else:
        rr, qq, pp = r(k),q(k),weight(k)*r(k)
    def coefficients(poly):
        values=[int(v) for v in poly]
        assert all(-(1<<63)<=v<(1<<63) for v in values)
        return "["+" ".join(map(str,values))+"]"
    return ('{ NameShort : "Pi" NameLong : "Pi" AlgorithmShort : "Ramanujan39" '
            'AlgorithmLong : "Ramanujan equation 39" Formula : { SeriesHypergeometric : { '
            'Power : -1 CoefficientP : 1 CoefficientQ : 1123 CoefficientD : 3528 '
            f'PolynomialP : {coefficients(pp)} PolynomialQ : {coefficients(qq)} '
            f'PolynomialR : {coefficients(rr)}'+' } } }\n')


def definition(ident,variant,stage):
    if ident==IDS[2]:
        cfg=stage/"equation39.cfg"
        cfg.write_text(eq39_config(variant=="paired"),encoding="ascii")
        return ["custom:"+str(cfg)],"Ramanujan39","Ramanujan equation 39"
    is_ram=ident==IDS[0]
    short="Ramanujan" if is_ram else "Chudnovsky"
    title="Ramanujan (1910)" if is_ram else "Chudnovsky (1988)"
    if variant=="custom":
        cfg=EXE.parent.parent/"Custom Formulas"/f"Pi - {short}.cfg"
        return ["custom:"+str(cfg)],short,title
    index=int(is_ram)+2*int(variant=="reduced")
    suffix=" (reduced)" if variant=="reduced" else ""
    return ["pi",f"-algorithm:{index}"],short+suffix,title+(" (reduced memory)" if suffix else "")


def evaluate(ident,places,stage,log,publish,variant,mode):
    stage.mkdir()
    args,label,title=definition(ident,variant,stage)
    ycd=stage/f"Pi - Hex - {label} - 0.ycd"
    cmd=[str(EXE),"pause:0","skip-warnings","custom",*args,f"-hex:{places}","-o",str(stage),
         "-od:1","-compress:-1","-verify:0","-mode:ram",*MODES[mode]]
    with log.open("wb") as stream, subprocess.Popen(cmd,cwd=stage,stdout=stream,stderr=subprocess.STDOUT,
                   stdin=subprocess.DEVNULL,creationflags=subprocess.CREATE_NO_WINDOW) as proc:
        try:
            while proc.poll() is None:
                if ycd.exists() and b"Base Converting:" in log.read_bytes():
                    break
                time.sleep(.008)
            trace=log.read_bytes()
            terms=SERIES_COUNT.findall(trace)
            if not ycd.exists() or len(terms)!=1 or b"Algorithm:  "+title.encode() not in trace:
                raise RuntimeError(trace[-2400:].decode("ascii","replace"))
            count=int(terms[0].replace(b",",b""))
            # The engine reports its binary-splitting term count; keep it
            # verbatim. A paired leaf represents two ordinary series terms.
            publish(packed(ycd,count,math.ceil(places*math.log10(16)),places,places))
        finally:
            if proc.poll() is None:
                proc.terminate()


def worker(conn,ident,plan,mode,checkpoint_fn=None):
    implementation=partial(evaluate,variant=plan["variant"],mode=plan["mode"])
    with patch.object(probes,"evaluate",implementation):
        probes.packet_worker(conn,ident,plan,mode,checkpoint_fn)


def variants(ident):
    return ("single","paired") if ident==IDS[2] else ("builtin","reduced","custom")


def check():
    assert sha(EXE)==json.loads(ENGINE_CONFIG.read_bytes())["solver_sha256"]
    with ctx.workdps(260),scratch_space(ROOT) as tmp:
        for ident in IDS:
            s,t=Fraction(0),Fraction(1)
            for k in range(65):
                if ident==IDS[1]:
                    s+=t*(13591409+545140134*k)
                    t*=Fraction(-(6*k+1)*(2*k+1)*(6*k+5),72*(k+1)**3*53360**3)
                else:
                    a,b,z=((1103,26390,Fraction(1,99**4)) if ident==IDS[0]
                           else (1123,21460,Fraction(-1,882**2)))
                    s+=t*(a+b*k)
                    t*=z*Fraction((2*k+1)*(4*k+1)*(4*k+3),32*(k+1)**3)
            scale={IDS[0]:9801/arb(8).sqrt(),IDS[1]:426880*arb(10005).sqrt(),IDS[2]:arb(3528)}[ident]
            reference=scale/(arb(s.numerator)/s.denominator)
            for variant in variants(ident):
                stage=Path(tmp)/f"{ident}-{variant}"
                values=[]
                evaluate(ident,140,stage,stage.with_suffix(".log"),values.append,variant,"all")
                packet=values[0]
                _,_,_,e=cutoff.HEADER.unpack_from(packet)
                m=int.from_bytes(memoryview(packet)[cutoff.HEADER.size:],"little",signed=True)
                assert abs(reference-arb((m,e)))<arb(2)**-560,(ident,variant)
    print("Direct rational sums agree with every solver variant",flush=True)


def probe(ident,n,variant,mode):
    history=ROOT/"tuning.jsonl"
    if history.exists():
        for line in history.read_text().splitlines():
            row=json.loads(line)
            if (ident,n,variant,mode)==(row["id"],row["hex_places"],row["variant"],row["mode"]):
                return row
    with scratch_space(ROOT) as tmp:
        stage=Path(tmp)/"work"
        times=[]
        t=time.perf_counter()
        evaluate(ident,n,stage,Path(tmp)/"solver.log",lambda p:times.append(time.perf_counter()-t),variant,mode)
    row=dict(id=ident,hex_places=n,variant=variant,mode=mode,seconds=times[0])
    with (ROOT/"tuning.jsonl").open("a",encoding="utf8") as f:
        f.write(json.dumps(row)+"\n")
    print("probe",ident,n,variant,mode,round(times[0],3),flush=True)
    return row


def timed(ident,plan,out,trial,retain):
    path=out/f"trial-{trial:02d}.json"
    if path.exists():
        return json.loads(path.read_bytes())
    def certificate(exponent,mantissa):
        if not retain:
            return {}
        header=struct.pack("<q",exponent)
        h=hashlib.sha256(header)
        h.update(mantissa)
        digest=h.hexdigest()
        dest=out/(digest+".bin")
        if not dest.exists():
            tmp=dest.with_suffix(".tmp")
            with tmp.open("wb") as f:
                f.write(header)
                f.write(mantissa)
            tmp.replace(dest)
        return dict(certificate_sha256=digest)
    with scratch_space(out) as tmp:
        stamp=datetime.now(timezone.utc).isoformat()
        row=deadline.timed(ident,dict(plan,scratch=tmp),"fresh targets",WINDOW,worker,certificate)
        assert row["deadline_qpc_ns"]-row["window_start_qpc_ns"]==WINDOW<=row["kill_requested_ns"]
        assert row["observed_exit_code"]==-15 and all(0<c["received_ns"]<=WINDOW for c in row["checkpoints"])
        row.pop("average_cpu_cores")
        row.pop("cpu_seconds")
        row.update(trial=trial,started_utc=stamp)
        for i,ck in enumerate(row["checkpoints"]):
            shutil.copyfile(Path(tmp)/f"{i}.log",out/f"trial-{trial:02d}-{i}.log")
        save(path,row)
    print(out.parent.name,ident,trial,row.get("work"),round((row.get("last_report_ns") or 0)/1e9,3),flush=True)
    return row


def make_plan(target,variant,mode):
    return dict(backend="native",implementation=f"Zen 4 Kizuna {variant} binary splitting, {mode} scheduler",
                workers=32 if mode=="all" else 16,variant=variant,mode=mode,schedule=[SEED,target],stride=target//8)


def tune():
    if (ROOT/"plan.json").exists():
        saved=json.loads((ROOT/"plan.json").read_bytes())
        assert saved["source_sha256"]==sha(Path(__file__)) and saved["controller_sha256"]==sha(ROOT/"deadline.py")
        return
    check()
    frozen={}
    for ident in IDS:
        n=120_000_000
        candidates=[probe(ident,n,v,"all") for v in variants(ident)]
        leader=min(candidates,key=lambda r:r["seconds"])
        candidates.append(probe(ident,n,leader["variant"],"physical"))
        winner=min(candidates,key=lambda r:r["seconds"])
        variant,mode=winner["variant"],winner["mode"]
        # Close to the final precision, recheck the two best distinct settings.
        large=round(n*(15.0/winner["seconds"])**(1/1.13)/1e6)*1_000_000
        finalists=sorted(candidates,key=lambda r:r["seconds"])[:2]
        tests=[probe(ident,large,r["variant"],r["mode"]) for r in finalists]
        result=min(tests,key=lambda r:r["seconds"])
        variant,mode=result["variant"],result["mode"]
        target=int(large*(18.35/result["seconds"])**(1/1.13)/1e6)*1_000_000
        for attempt in range(8):
            plan=make_plan(target,variant,mode)
            folder=ROOT/"pilots"/f"{ident}-{attempt+1}"
            if (folder/"plan.json").exists() and json.loads((folder/"plan.json").read_bytes())!=plan:
                folder=ROOT/"pilots"/f"{ident}-{variant}-{mode}-{target}"
            folder.mkdir(parents=True,exist_ok=True)
            save(folder/"plan.json",plan)
            trial=timed(ident,plan,folder,1,False)
            hit=trial.get("work")==target
            sec=(trial.get("last_report_ns") or 0)/1e9
            if hit and 17.6<=sec<=19.1:
                break
            if hit and attempt>=2 and sec<19.1:
                break
            ratio=(18.55/sec)**(1/1.13) if hit else .93
            target=max(1_000_000,int(target*ratio/1e6)*1_000_000)
        else:
            raise RuntimeError(f"{ident} failed to calibrate a sustainable target")
        frozen[ident]=plan
    save(ROOT/"plan.json",dict(cpu=json.loads((PERF/"campbell_zen4/results/configuration.json").read_bytes())["cpu"],
        budget_ns=WINDOW,repeats=10,plans=frozen,engine=str(EXE),engine_sha256=sha(EXE),source_sha256=sha(Path(__file__)),
        controller_sha256=sha(ROOT/"deadline.py"),report_sha256=sha(PERF.parent.parent/"Pi_Atlas_Report.pdf")))


def run():
    config=json.loads((ROOT/"plan.json").read_bytes())
    assert config["source_sha256"]==sha(Path(__file__)) and config["engine_sha256"]==sha(EXE)
    assert config["controller_sha256"]==sha(ROOT/"deadline.py")
    out=ROOT/"results"
    for ident,plan in config["plans"].items():
        (out/ident).mkdir(parents=True,exist_ok=True)
        if ident==IDS[2]:
            (out/ident/"equation39.cfg").write_text(eq39_config(plan["variant"]=="paired"),encoding="ascii")
    for i in range(10):
        # Rotate the order so that each formula occupies each position.
        for ident in IDS[i%3:]+IDS[:i%3]:
            timed(ident,config["plans"][ident],out/ident,i+1,True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("action",choices=("check","tune","run"))
    args=parser.parse_args()
    {"check":check,"tune":tune,"run":run}[args.action]()
