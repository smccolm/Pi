"""Time complete, self-contained Campbell computations. Verify in the parent afterwards."""
import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
import winreg

from kizuna import EXE, HERE, evaluate, contain_children
from special import compute
from coretrace import physical_masks
from flint import arb, ctx
import cutoff
from ten_verify import decode, encode, score

PERF = HERE.parent
BUDGET = 10_000_000_000


@contextmanager
def scratch_space(out):
    tmp = tempfile.TemporaryDirectory(dir=out)
    try:
        yield tmp.name
    finally:
        # Job teardown is asynchronous on Windows. A dying solver may
        # briefly own a file handle after the timed worker has already joined.
        for i in range(60):
            try:
                tmp.cleanup()
                break
            except PermissionError:
                if i == 59:
                    raise
                time.sleep(.1)


def save(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2)+"\n",encoding="utf8")
    tmp.replace(path)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def checkpoints(ident,plan,mode):
    handle = contain_children()
    if ident != "Campbell-13260":
        raise ValueError(ident)
    yield compute(plan["seed_terms"])
    i = 0
    root = Path(plan["scratch"])
    while handle:
        n = plan["target"] + i*plan["stride"]
        yield evaluate(n,root/str(i),root/f"{i}.txt",plan["smt"],True,True,plan["squared"],True,plan["tasks"])
        i += 1


def run(out,target,smt,squared,tasks,repeats,pilot):
    out = out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    certs = out/"certificates"
    certs.mkdir(exist_ok=True)
    old = PERF/"chudnovsky/y-results"
    solver_hash = sha(EXE)
    assert solver_hash == json.loads((old/"configuration.json").read_bytes())["solver_sha256"]
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
        cpu = winreg.QueryValueEx(key,"ProcessorNameString")[0].strip()
    masks = physical_masks()
    assert len(masks) == 16
    plan = dict(backend="native",implementation="Campbell finite sum via specialized elliptic recurrence",
                workers=32 if smt else 16,target=target,stride=max(1024,target//8),seed_terms=750,
                smt=smt,squared=squared,tasks=tasks)
    sources = list(HERE.glob("*.py")) + [PERF/"cutoff.py", PERF/"ten_verify.py", PERF/"campbell/formula.py",
                  PERF/"campbell/check_formula.py",PERF/"campbell_y/expression.py",PERF/"chudnovsky/external.py"]
    config = dict(cpu=cpu,physical_core_masks=[hex(m) for m in masks],exe=str(EXE),exe_sha256=solver_hash,
                  budget_ns=BUDGET,repeats=repeats,pilot=pilot,plan=plan,
                  sources={str(p.relative_to(PERF)):sha(p) for p in sources})
    config_path = out/"configuration.json"
    if config_path.exists() and json.loads(config_path.read_bytes()) != config:
        raise ValueError("Choose a fresh directory for different settings")
    save(config_path,config)
    def retain(value,_):
        raw = encode(value)
        key = hashlib.sha256(raw).hexdigest()
        path = certs/(key+".bin")
        if not path.exists():
            path.write_bytes(raw)
        return dict(certificate_sha256=key)
    rows = []
    for i in range(1,repeats+1):
        path = out/f"trial-{i:02d}.json"
        if path.exists():
            row = json.loads(path.read_bytes())
        else:
            stamp = datetime.now(timezone.utc).isoformat()
            with scratch_space(out) as scratch:
                root = Path(scratch)
                row = cutoff.timed("Campbell-13260",dict(plan,scratch=scratch),"fresh-targets",BUDGET,
                                   checkpoint_fn=checkpoints,verifier=retain)
                # Controller CPU seconds exclude the child arithmetic process.
                row.pop("cpu_seconds")
                row.pop("average_cpu_cores")
                row.update(trial=i,started_utc=stamp)
                for j,ck in enumerate(row["checkpoints"][1:]):
                    f = root/str(j)/"campbell.cfg"
                    archive = out/f'Campbell-{ck["steps"]}.cfg'
                    if not archive.exists():
                        shutil.copyfile(f,archive)
                    assert sha(f) == sha(archive)
                    ck["cfg_sha256"] = sha(archive)
                    log = root/f"{j}.txt"
                    ck["solver_log"] = f"trial-{i:02d}-{j}.txt"
                    shutil.copyfile(log,out/ck["solver_log"])
                    assert b"Campbell 13260 elliptic finite sum" in log.read_bytes()
                    ck["core_audit"] = json.loads((root/f"{j}.cores.json").read_bytes())
                interrupted = root / f'{max(0,len(row["checkpoints"])-1)}.txt'
                if interrupted.exists():
                    shutil.copyfile(interrupted,out/f"trial-{i:02d}-interrupted.txt")
            save(path,row)
        assert row["deadline_qpc_ns"]-row["window_start_qpc_ns"] == BUDGET <= row["kill_requested_ns"]
        assert row["observed_exit_code"] == -15
        assert all(0 < c["received_ns"] <= BUDGET for c in row["checkpoints"])
        assert not rows or rows[-1]["deadline_qpc_ns"] <= row["window_start_qpc_ns"]
        rows.append(row)
        print(i,row.get("steps"),"terms represented;",(row["last_report_ns"] or 0)/1e9,"s",flush=True)
    if pilot:
        return
    ctx.threads = 32
    memo = {}
    for row in rows:
        key = row["certificate_sha256"]
        path = certs/(key+".bin")
        if sha(path) != key:
            raise ArithmeticError("Changed certificate")
        if key not in memo:
            m,e = decode(path.read_bytes())
            memo[key] = score(m,e,row["working_dps"])
            verify = [sys.executable,str(HERE/"finite_check.py"),str(path),str(row["steps"]),str(row["working_dps"])]
            memo[key]["finite_sum_check"] = json.loads(subprocess.check_output(verify))
        row.update(memo[key])
        assert row["integer_part_matches"] and row["candidate_mismatch_digit"] != row["pi_mismatch_digit"]
        save(out/f'trial-{row["trial"]:02d}.json',row)
    ref = old/"summary.json"
    scores = [r["matching_digits"] for r in rows]
    benchmark = json.loads(ref.read_bytes())["ycruncher"]
    assert benchmark["scores"] == [288988796]*10
    report = PERF.parent.parent/"Pi_Atlas_Report.pdf"
    report_hash = sha(report)
    assert report_hash == json.loads((PERF/"ten_second_results/published.json").read_bytes())["output_sha256"][report.name]
    summary = dict(cpu=cpu,trials=repeats,seconds_per_trial=10,scores=scores,best=max(scores),
                   median=statistics.median(scores),mean_correct_digits_per_second=statistics.mean(scores)/10,
                   terms_represented=[r["steps"] for r in rows],
                   last_receipt_seconds=[r["last_report_ns"]/1e9 for r in rows],
                   physical_cores_observed=[r["checkpoints"][-1].get("core_audit",{}).get("cores_with_measured_cpu",0)
                                            for r in rows],
                   reference_digits=benchmark["best"],reference_sha256=sha(ref),
                   beat_reference=max(scores)>benchmark["best"],report_pdf_sha256=report_hash)
    save(out/"summary.json",summary)
    print(json.dumps(summary),flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--target",type=int,required=True)
    p.add_argument("--smt",action="store_true")
    p.add_argument("--unsquared",action="store_true")
    p.add_argument("--tasks",type=int,default=0)
    p.add_argument("--pilot",action="store_true")
    a = p.parse_args()
    if a.target < 1000:
        p.error("target must exceed the seed checkpoint")
    run(a.out,a.target,a.smt,not a.unsquared,a.tasks,1 if a.pilot else 10,a.pilot)
