"""Local Campbell tuning and ten frozen 20-second QPC trials."""
import argparse
from datetime import datetime,timezone
import hashlib
import json
import math
from pathlib import Path
import shutil
import struct
import sys
import time
from unittest.mock import patch

from elliptic import PROFILE,RATE,generate,remainder
import engine
import bench as prior
from formula import direct
from special import tail
from flint import arb,ctx
from run import save,sha,scratch_space
from coretrace import physical_masks
from cutoff import HEADER

ROOT=Path(__file__).resolve().parent
PERF=ROOT.parent
PEERS=PERF/"twenty_second_series"
sys.path.append(str(PEERS))
import deadline

WINDOW=20_000_000_000
ID="Campbell-13260"


def read(path):
    return json.loads(path.read_bytes())


def plan(n,method,block,tasks=24,smt=False):
    return dict(backend="native",implementation="Campbell finite sum via elliptic Landen updates and terminal polynomials",
                workers=32 if smt else 16,seed_terms=750,target=n,stride=n//8,method=method,block=block,
                tasks=tasks,framework="taskqueue",allocator="malloc",smt=smt)


def worker(conn,ident,settings,mode,fn=None):
    with patch.object(engine,"generate",generate):
        prior.packet_worker(conn,ident,settings,mode,fn)


def probe(settings,n,check=False):
    with scratch_space(ROOT) as tmp,patch.object(engine,"generate",generate):
        stage=Path(tmp)/"0"
        captured=[]
        ctx.threads=settings["workers"]
        start=time.perf_counter()
        engine.execute(settings,n,stage,lambda b:captured.append((time.perf_counter()-start,b)))
        sec,packet=captured.pop()
        steps,digits,work,e=HEADER.unpack_from(packet)
        assert steps==n and work>=0
        if check:
            m=int.from_bytes(memoryview(packet)[HEADER.size:],"little",signed=True)
            with ctx.workdps(digits+80):
                value=arb((m,e))
                assert abs(value-direct(n))<arb(10)**(4-digits) and abs(value-arb.pi())>arb(10)**(10-digits)
                assert remainder(n).overlaps(tail(n))
        row=dict(n=n,method=settings["method"],block=settings["block"],tasks=settings["tasks"],smt=settings["smt"],
                 seconds=sec,solver_updates=work,direct_sum_checked=check,config_sha256=sha(stage/"program.cfg"),
                 physical_cores=read(stage/"cores.json")["cores_with_measured_cpu"])
        if not check:
            assert row["physical_cores"]==16
        with (ROOT/"tuning.jsonl").open("a",encoding="utf8") as f:
            f.write(json.dumps(row)+"\n")
        print("probe",n,row["method"],row["block"],row["tasks"],round(sec,3),flush=True)
        return sec


def trial(out,p,i,retain):
    out.mkdir(parents=True,exist_ok=True)
    record=out/f"trial-{i:02d}.json"
    if record.exists():
        row=read(record)
        assert row["plan"]==p
        return row
    def store(e,data):
        if not retain:
            return {}
        header=struct.pack("<q",e)
        h=hashlib.sha256(header)
        h.update(data)
        key=h.hexdigest()
        path=out/(key+".bin")
        if not path.exists():
            tmp=path.with_suffix(".tmp")
            with tmp.open("wb") as f:
                f.write(header)
                f.write(data)
            tmp.replace(path)
        return dict(certificate_sha256=key)
    with scratch_space(out) as scratch:
        stamp=datetime.now(timezone.utc).isoformat()
        row=deadline.timed(ID,dict(p,scratch=scratch),"fresh targets",WINDOW,worker,store)
        row.pop("cpu_seconds")
        row.pop("average_cpu_cores")
        row.update(trial=i,started_utc=stamp,plan=p)
        row["core_evidence"]=read(Path(scratch)/"0/cores.json")
        for k,ck in enumerate(row["checkpoints"][1:]):
            stage=Path(scratch)/str(k)
            cfg=out/f'campbell-{ck["steps"]}.cfg'
            if not cfg.exists():
                shutil.copyfile(stage/"program.cfg",cfg)
            ck["formula_sha256"]=sha(stage/"program.cfg")
            assert sha(cfg)==ck["formula_sha256"]
            ck["solver_log"]=f"trial-{i:02d}-{k}.log"
            shutil.copyfile(stage/"solver.log",out/ck["solver_log"])
        assert row["kill_requested_ns"]>=WINDOW==row["deadline_qpc_ns"]-row["window_start_qpc_ns"]
        assert row["observed_exit_code"]==-15 and all(0<c["received_ns"]<=WINDOW for c in row["checkpoints"])
        save(record,row)
        print(out.name,i,row.get("steps"),round((row.get("last_report_ns") or 0)/1e9,4),flush=True)
        return row


def sources():
    files=[ROOT/"bench20.py",ROOT/"elliptic.py",PROFILE/"engine.py",PROFILE/"program.py",PROFILE/"bench.py",
           PERF/"campbell_zen4/special.py",PERF/"campbell_zen4/coretrace.py",PEERS/"deadline.py",PERF/"campbell/formula.py"]
    return {str(p.relative_to(PERF)):sha(p) for p in files}


def tune():
    dest=ROOT/"settings.json"
    if dest.exists():
        assert read(dest)["sources"]==sources()
        return
    reference=read(PEERS/"plan.json")
    assert sha(engine.EXE)==reference["engine_sha256"] and len(physical_masks())==16
    n=1_800_000
    plans=[plan(n,"series8",4),plan(n,"quartic8",4),plan(n,"mixed8",3),plan(n,"quartic16",4)]
    # Cover both parities and both sides of a terminal-degree transition.
    for method in ("quartic8","mixed8","quartic16"):
        for small in (3,35,179):
            probe(plan(small,method,3),small,True)
    measured=[(probe(p,n),p) for p in plans]
    _,leading=min(measured,key=lambda pair:pair[0])
    for settings in (dict(leading,tasks=16),dict(leading,block=6,tasks=24),dict(leading,tasks=32,smt=True)):
        measured.append((probe(settings,n),settings))
    elapsed,winner=min(measured,key=lambda pair:pair[0])
    target=round(n*(18.45/elapsed)**.88/5000)*5000
    pilots=ROOT/"pilots"
    for attempt in range(8):
        p=dict(winner,target=target,stride=target//8)
        folder=pilots/f'{p["method"]}-b{p["block"]}-t{p["tasks"]}-{target}'
        first=trial(folder,p,1,False)
        if first.get("steps")==target and 17.65<=first["last_report_ns"]/1e9<=19.15:
            second=trial(folder,p,2,False)
            if second.get("steps")==target and second["last_report_ns"]<=19.3e9:
                break
            last=second
        else:
            last=first
        factor=(18.5/(last["last_report_ns"]/1e9))**.88 if last.get("steps")==target else .93
        target=round(target*factor/5000)*5000
    else:
        raise RuntimeError("No stable full-packet target in pilot range")
    save(dest,dict(cpu=reference["cpu"],engine=str(engine.EXE),engine_sha256=sha(engine.EXE),
        budget_ns=WINDOW,repeats=10,plan=p,sources=sources(),peers_sha256=sha(PEERS/"results/comparison.json"),
        report_sha256=sha(PERF.parent.parent/"Pi_Atlas_Report.pdf")))


def run():
    cfg=read(ROOT/"settings.json")
    assert cfg["sources"]==sources() and sha(engine.EXE)==cfg["engine_sha256"]
    last=0
    for i in range(1,cfg["repeats"]+1):
        row=trial(ROOT/"results",cfg["plan"],i,True)
        assert row["window_start_qpc_ns"]>=last
        last=row["deadline_qpc_ns"]


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("mode",choices=("tune","run"))
    args=parser.parse_args()
    {"tune":tune,"run":run}[args.mode]()
