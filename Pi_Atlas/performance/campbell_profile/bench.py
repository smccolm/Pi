"""Run frozen settings with the Atlas QPC deadline and retain the received dyadic."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import time
import traceback
from unittest.mock import patch
import winreg

from engine import execute, EXE, ROOT
from kizuna import contain_children
from coretrace import physical_masks
from special import compute
from run import BUDGET, scratch_space, sha, save
from flint import ctx
import cutoff
from ten_verify import encode


def packet_worker(conn, ident, plan, mode, checkpoint_fn=None):
    try:
        import native
        native.self_check()
        ctx.threads = plan["workers"]
        conn.send(("ready", os.getpid()))
        start = conn.recv()
        delay = (start-time.perf_counter_ns())/1e9
        if delay > 0:
            time.sleep(delay)
        while time.perf_counter_ns() < start:
            pass
        job = contain_children()
        value, n, digits, work = compute(plan["seed_terms"])
        m, e = value.mid().man_exp()
        z = int(m)
        conn.send_bytes(cutoff.HEADER.pack(n,digits,work,int(e))+
                        z.to_bytes((abs(z).bit_length()+8)//8,"little",signed=True))
        i = 0
        while job:
            execute(plan, plan["target"] + i*plan["stride"], Path(plan["scratch"])/str(i), conn.send_bytes)
            i += 1
    except (BrokenPipeError, EOFError):
        pass
    except Exception:
        conn.send_bytes(b"ERROR "+traceback.format_exc().encode("utf8"))
    finally:
        conn.close()


def main(out, target, count):
    out = out.resolve()
    out.mkdir(exist_ok=True)
    certs = out/"certificates"
    certs.mkdir(exist_ok=True)
    perf = ROOT.parent
    plan = dict(backend="native",implementation="Campbell quartic Landen recurrence with terminal elliptic polynomials",
                workers=16, target=target, stride=target//8, seed_terms=750, method="series8",
                block=4, tasks=24, framework="taskqueue", allocator="malloc", smt=False)
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
        cpu = winreg.QueryValueEx(key,"ProcessorNameString")[0].strip()
    masks = physical_masks()
    engine_hash = sha(EXE)
    assert len(masks)==16 and engine_hash==json.loads((perf/"campbell_zen4/results/configuration.json").read_bytes())["exe_sha256"]
    sources = [ROOT/f for f in ("bench.py","engine.py","program.py")]
    sources += [perf/f for f in ("cutoff.py","campbell_zen4/coretrace.py","campbell_zen4/special.py",
                                 "campbell_zen4/field.py","campbell_y/expression.py","campbell/formula.py")]
    config = dict(cpu=cpu,physical_core_masks=[hex(m) for m in masks],exe=str(EXE),exe_sha256=engine_hash,
                  budget_ns=BUDGET, repeats=count, plan=plan,sources={str(p.relative_to(perf)):sha(p) for p in sources})
    conf = out/"configuration.json"
    if conf.exists() and json.loads(conf.read_bytes()) != config:
        raise ValueError("Choose a new output directory for changed settings")
    save(conf,config)
    def retain(value, digits):
        raw = encode(value)
        key = hashlib.sha256(raw).hexdigest()
        path = certs/(key+".bin")
        if not path.exists():
            path.write_bytes(raw)
        return dict(certificate_sha256=key)
    previous = 0
    for i in range(1,count+1):
        path = out/f"trial-{i:02d}.json"
        if path.exists():
            row = json.loads(path.read_bytes())
        else:
            stamp = datetime.now(timezone.utc).isoformat()
            with scratch_space(out) as scratch, patch.object(cutoff,"worker",packet_worker):
                row = cutoff.timed("Campbell-13260",dict(plan,scratch=scratch),"fresh-targets",BUDGET,verifier=retain)
                row.pop("average_cpu_cores")
                row.pop("cpu_seconds")
                row.update(trial=i, started_utc=stamp)
                for j,ck in enumerate(row["checkpoints"][1:]):
                    root = Path(scratch)/str(j)
                    cfg = out/f'Campbell-{ck["steps"]}.cfg'
                    if not cfg.exists():
                        shutil.copyfile(root/"program.cfg",cfg)
                    ck["cfg_sha256"] = sha(cfg)
                    assert ck["cfg_sha256"] == sha(root/"program.cfg")
                    ck["solver_log"] = f"solver-{i:02d}-{j}.log"
                    shutil.copyfile(root/"solver.log",out/ck["solver_log"])
                    ck["core_audit"] = json.loads((root/"cores.json").read_bytes())
                first_audit = Path(scratch)/"0"/"cores.json"
                if first_audit.exists():
                    row["main_target_core_audit"] = json.loads(first_audit.read_bytes())
            save(path,row)
        assert row["deadline_qpc_ns"]-row["window_start_qpc_ns"] == BUDGET <= row["kill_requested_ns"]
        assert row["observed_exit_code"] == -15 and row["window_start_qpc_ns"] >= previous
        assert all(0<c["received_ns"]<=BUDGET for c in row["checkpoints"])
        previous = row["deadline_qpc_ns"]
        print(i,row.get("steps"),round((row["last_report_ns"] or 0)/1e9,4),flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("directory")
    p.add_argument("target",type=int)
    p.add_argument("count",type=int)
    a = p.parse_args()
    main(ROOT/a.directory,a.target,a.count)
