"""Kizuna runner and checked YCD-to-Atlas pipe packet conversion."""
import argparse
import hashlib
import json
import math
import mmap
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from program import ROOT,generate,RATE
from kizuna import EXE
from coretrace import CoreTrace
from cutoff import HEADER
from flint import arb,ctx


def packed(path,n,digits,depth,places):
    with path.open("rb") as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as source:
        end=source.find(b"\0",0,1024)
        hdr=source[:end]
        fields=dict(s.split(b":\t",1) for s in hdr.splitlines() if b":\t" in s)
        words=(places+15)//16
        if (end<0 or not hdr.endswith(b"EndHeader\r\n\r\n") or fields[b"FileVersion"]!=b"1.1.0"
                or fields[b"Base"]!=b"16" or fields[b"BlockID"]!=b"0" or int(fields[b"Blocksize"])!=places
                or not fields[b"FirstDigits"].startswith(b"3.") or len(source)<end+1+words*8):
            raise ValueError("Invalid hexadecimal output")
        limbs=np.ndarray((words,),dtype="<u8",buffer=source,offset=end+1)
        expected=fields[b"FirstDigits"][2:].lower()
        if not "".join(f"{w:016x}" for w in limbs[:4]).encode().startswith(expected):
            raise ValueError("Header and payload disagree")
        buf=bytearray(HEADER.size+8*words+1)
        HEADER.pack_into(buf,0,n,digits,depth,-64*words)
        target=np.ndarray((words,),dtype="<u8",buffer=buf,offset=HEADER.size)
        target[:]=limbs[::-1]
        if places%16:
            target[0]=int(target[0]) & ((1<<64)-(1<<(4*(16-places%16))))
        buf[-1]=3
        del limbs,target
    return buf


def execute(plan,n,folder,publish):
    folder.mkdir()
    digits=math.ceil(n*RATE)+48
    places=math.ceil((digits+120)/math.log10(16))
    body,depth=generate(n,plan["method"],plan["block"])
    cfg=folder/"program.cfg"
    cfg.write_text(body,encoding="ascii")
    log=folder/"solver.log"
    filepath=folder/"Pi - Hex - Campbell13260 - 0.ycd"
    cmd=[str(EXE),"pause:0","skip-warnings","custom","custom:"+str(cfg),f"-hex:{places}",
         "-o",str(folder),"-od:1","-compress:-1","-verify:0","-mode:ram"]
    if not plan.get("smt",False):
        cmd.append("-noSMT")
    cmd.append(f'-TD:{plan["tasks"]}')
    if plan.get("allocator"):
        cmd.append("-MA:"+plan["allocator"])
    if plan.get("framework"):
        cmd.append("-PF:"+plan["framework"])
    with log.open("wb") as out:
        with subprocess.Popen(cmd,cwd=folder,stdin=subprocess.DEVNULL,stdout=out,stderr=subprocess.STDOUT,
                              creationflags=subprocess.CREATE_NO_WINDOW) as proc:
            audit=CoreTrace(proc.pid,plan.get("smt",False))
            stored=False
            try:
                while proc.poll() is None:
                    if not stored:
                        audit.sample()
                        if audit.audit_complete:
                            (folder/"cores.json").write_text(json.dumps(audit.close()))
                            stored=True
                    # The packed writer renames "(incomplete).ycd" when done.
                    # Also require the solver's subsequent base-conversion marker.
                    if filepath.exists() and b"Base Converting:" in log.read_bytes():
                        break
                    time.sleep(.01 if stored else .04)
                if not filepath.exists():
                    raise RuntimeError(log.read_bytes()[-1700:].decode("ascii","replace"))
                packet=packed(filepath,n,digits,depth,places)
                publish(packet)
            finally:
                if not stored:
                    (folder/"cores.json").write_text(json.dumps(audit.close()))
                if proc.poll() is None:
                    proc.terminate()


def probe(plan,n,check):
    from formula import direct
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        root=Path(tmp)/"work"
        result=[]
        start=time.perf_counter()
        execute(plan,n,root,lambda b:result.append((time.perf_counter()-start,b)))
        elapsed,buf=result[0]
        _,d,_,e=HEADER.unpack_from(buf)
        if check:
            m=int.from_bytes(memoryview(buf)[HEADER.size:],"little")
            with ctx.workdps(d+80):
                v=arb((m,e))
                assert abs(v-direct(n))<arb(10)**(4-d),(n,plan,v-direct(n))
                assert abs(v-arb.pi())>arb(10)**(10-d)
        row=dict(plan=plan,n=n,seconds=elapsed,core_audit=json.loads((root/"cores.json").read_bytes()),
                 cfg_sha256=hashlib.sha256((root/"program.cfg").read_bytes()).hexdigest())
        with (ROOT/"tuning.jsonl").open("a") as f:
            f.write(json.dumps(row)+"\n")
        print(n,plan,round(elapsed,4),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("n",type=int)
    p.add_argument("methods",nargs="+")
    p.add_argument("--tasks",type=int,default=24)
    p.add_argument("--block",type=int,default=3)
    p.add_argument("--allocator",default="")
    p.add_argument("--framework",default="")
    p.add_argument("--smt",action="store_true")
    p.add_argument("--check",action="store_true")
    a=p.parse_args()
    for method in a.methods:
        probe(dict(method=method,block=a.block,tasks=a.tasks,allocator=a.allocator,framework=a.framework,smt=a.smt),a.n,a.check)
