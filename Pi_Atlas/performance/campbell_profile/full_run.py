"""Profile the frozen 1,880,000-term program, allowing the solver to exit normally."""
import hashlib
import json
import math
import multiprocessing as mp
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import threading
import time

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent/"campbell_zen4"
sys.path.insert(0,str(OLD))
import kizuna
from special import RATE,compute
from coretrace import CoreTrace
from flint import arb,ctx
from ten_verify import encode

N = 1_880_000
now = time.perf_counter


def save(path,data):
    path.write_text(json.dumps(data,indent=2)+"\n",encoding="utf8")


def worker(conn,out):
    ctx.threads=16
    conn.send("ready")
    start=conn.recv()
    times={}
    def mark(name):
        times[name]=now()-start
    compute(750)
    mark("fallback_computed")
    wrap=kizuna.tail
    def timed_tail(n):
        mark("tail_start")
        value=wrap(n)
        mark("tail_end")
        return value
    kizuna.tail=timed_tail
    cfg=out/"original.cfg"
    body,count=kizuna.program(N)
    cfg.write_text(body,encoding="ascii")
    digits=math.ceil(N*RATE)+48
    places=math.ceil((digits+120)/math.log10(16))
    mark("program_ready")
    events=[]
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        command=[str(kizuna.EXE),"pause:0","skip-warnings","custom","custom:"+str(cfg),
                 f"-hex:{places}","-o",tmp,"-od:1","-compress:-1","-verify:0","-mode:ram","-noSMT","-TD:24"]
        with subprocess.Popen(command,cwd=tmp,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW) as p:
            hex_written=threading.Event()
            def observe():
                with (out/"solver.log").open("wb") as log:
                    for line in p.stdout:
                        stamp=now()-start
                        log.write(line)
                        title=line.decode("ascii","replace").strip()
                        if title:
                            events.append((stamp,title))
                        if title=="Base Converting:":
                            hex_written.set()
            watcher=threading.Thread(target=observe)
            watcher.start()
            audit=CoreTrace(p.pid)
            while not hex_written.wait(.025) and p.poll() is None:
                audit.sample()
            if not hex_written.is_set():
                watcher.join()
                if not hex_written.is_set():
                    raise RuntimeError("Solver exited before hexadecimal output")
            mark("decode_start")
            z,e=kizuna.read_packed(Path(tmp)/"Pi - Hex - Campbell13260 - 0.ycd",places)
            with ctx.workdps(digits):
                value=arb((z,e)).mid()
            mark("decode_end")
            raw=encode(value)
            mark("encoded")
            conn.send_bytes(raw)
            mark("sent")
            p.wait()
            mark("solver_joined")
            watcher.join()
            assert p.returncode==0
            trace=audit.close()
    conn.send(dict(times=times,events=events,core_audit=trace,terms=N,working_dps=digits,depth=count))


def main():
    out=ROOT/"full-profile"
    out.mkdir(exist_ok=False)
    parent,child=mp.get_context("spawn").Pipe()
    p=mp.get_context("spawn").Process(target=worker,args=(child,out))
    p.start()
    child.close()
    assert parent.recv()=="ready"
    start=now()
    parent.send(start)
    raw=parent.recv_bytes()
    received=now()-start
    data=parent.recv()
    p.join()
    assert p.exitcode==0
    data["times"]["received"]=received
    data["certificate_sha256"]=hashlib.sha256(raw).hexdigest()
    (out/"checkpoint.bin").write_bytes(raw)
    events=data.pop("events")
    save(out/"timestamps.json",events)
    op=[(s,x) for s,x in events if x.endswith("...")]
    begin=next(s for s,x in events if x=="Begin Computation:")
    inv=[s for s,x in op if x=="Large Invsqrt..."]
    assert len(inv)==data["depth"],len(inv)
    # First inverse square root constructs sx. The second starts g0.
    agm=inv[1]
    # The last geometric mean is followed by multiplication and the shift for P.
    end_idx=next(i for i,(s,x) in enumerate(op) if s==inv[-1])
    assert [x for _,x in op[end_idx+1:end_idx+3]]==["Large Multiply...","Shift..."]
    final=op[end_idx+3][0]
    output=next(s for s,x in events if x=="Writing Hexadecimal Digits:")
    base=next(s for s,x in events if x=="Base Converting:")
    dec=next(s for s,x in events if x=="Writing Decimal Digits:")
    t=data["times"]
    marks=[("fallback",t["fallback_computed"]),("formula generation before tail",t["tail_start"]),
           ("finite tail",t["tail_end"]),("finish program and write config",t["program_ready"]),
           ("solver startup and allocation",begin),("algebraic seed",agm),
           ("AGM recurrence",final),("weighted final combination and division",output),
           ("hexadecimal output",base),("detect ready output",t["decode_start"]),
           ("decode and form dyadic",t["decode_end"]),("serialize",t["encoded"]),("IPC delivery",received)]
    prev=0
    stages={}
    for key,stamp in marks:
        stages[key]=stamp-prev
        prev=stamp
    data.update(stages_seconds=stages,solver_base_conversion_seconds=dec-base,
                solver_decimal_output_seconds=next(float(re.search(r"Time:\s*([\d.]+)",x)[1])
                    for s,x in events if s>dec and x.startswith("Time:")),
                solver_exited_naturally=True)
    save(out/"profile.json",data)
    print(json.dumps(stages),received,flush=True)


if __name__=="__main__":
    main()
