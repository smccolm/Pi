"""Keep tuning and scored trials local to this follow-up experiment."""
from pathlib import Path
import sys
from unittest.mock import patch

import kernels
import bench20 as original
from profile_run import N, OLD, ROOT, profile


def probe(n, method, width, tasks=32, smt=True, check=False):
    p = original.plan(n,method,width,tasks,smt)
    with patch.object(original,"ROOT",ROOT), patch.object(original,"generate",kernels.generate):
        return original.probe(p,n,check)


def worker(conn, ident, settings, mode, fn=None):
    with patch.object(original.engine,"generate",kernels.generate):
        original.prior.packet_worker(conn,ident,settings,mode,fn)


def timed(out, p, i, retain):
    with patch.object(original,"worker",worker):
        return original.trial(out,p,i,retain)


def tune():
    for name in ["symmetric-0","symmetric-2","symmetric-10","paired-10"]:
        for n in (3,57,179):
            probe(n,name,3,check=True)
    for name,width in [("quartic16",4),("symmetric-0",3),("symmetric-2",3),
                       ("symmetric-10",3),("paired-10",3),("symmetric-32",5)]:
        probe(N,name,width)


def profiles(method,width,tasks,smt):
    return profile("optimized",lambda n,unused,unused_width: kernels.generate(n,method,width),tasks,smt)


def freeze(p):
    prev = original.read(OLD/"settings.json")
    sources = prev["sources"].copy()
    for path in [Path(__file__).resolve(),ROOT/"kernels.py",OLD/"score20.py"]:
        sources[str(path.relative_to(ROOT.parent))] = original.sha(path)
    prev.update(plan=p,sources=sources)
    original.save(ROOT/"settings.json",prev)


def campaign(method,width,tasks,smt,target):
    cfg_path = ROOT/"settings.json"
    if not cfg_path.exists():
        for attempt in range(9):
            p = dict(original.read(OLD/"settings.json")["plan"],method=method,block=width,
                     tasks=tasks,smt=smt,target=target,stride=target//8,
                     implementation=f"Campbell finite sum using {method}, terminal block {width}")
            out = ROOT/"pilots"/f"{method}-w{width}-t{tasks}-{smt}-n{target}"
            timings = []
            for i in (1,2):
                r = timed(out,p,i,False)
                if r.get("steps") != target:
                    break
                timings.append(r["last_report_ns"]/1e9)
            if len(timings)==2 and 18.5<=max(timings)<=19.5:
                freeze(p)
                print("frozen",method,width,tasks,smt,target,timings,flush=True)
                break
            scale = .955 if len(timings)<2 else (19.0/max(timings))**.88
            target = round(target*scale/5000)*5000
        else:
            raise RuntimeError("Unable to choose stable target")
    cfg = original.read(cfg_path)
    assert cfg["engine_sha256"] == original.sha(original.engine.EXE)
    assert all(original.sha(ROOT.parent/key)==v for key,v in cfg["sources"].items())
    for i in range(1,11):
        timed(ROOT/"results",cfg["plan"],i,True)


def score():
    import score20
    with patch.object(score20,"ROOT",ROOT):
        score20.main()
    result = original.read(ROOT/"results/comparison.json")
    base = original.read(ROOT/"baseline/profile.json")
    opt = original.read(ROOT/"optimized/profile.json")
    chud = original.read(ROOT/"chudnovsky/profile.json")
    prev = original.read(OLD/"results/comparison.json")
    previous_score = prev["campbell"]["best"]
    matched = base["checkpoint_sha256"] == opt["checkpoint_sha256"]
    if not matched:
        ref = score20.PEERS/"results"
        bounds = score20.proposed_bounds(score20.load_value(ref/"crosscheck.bin"),
                                         original.read(ref/"crosscheck.json")["hex_places"])
        path = ROOT/"optimized/checkpoint.bin"
        assert original.sha(path) == opt["checkpoint_sha256"]
        witness = score20.decimal_score(path,opt["working_dps"]+48,bounds)
        assert witness["matching_digits"] == previous_score
        witness["finite_tail_relative_error_upper"] = score20.check_finite(path,N,opt["working_dps"],bounds)
    else:
        assert base["checkpoint_sha256"] in prev["campbell"]["certificates"]
        witness = prev["campbell"]["certificates"][base["checkpoint_sha256"]]
    original.save(ROOT/"results/profile-comparison.json",
        dict(terms=N, matched_hex_places=base["hex_places"], baseline=base,optimized=opt,
             matched_precision_chudnovsky=chud, matched_profile_bytes=matched,
             optimized_profile_witness=witness, frozen_plan=result["campbell"]["settings"],
             previous_20s_best=previous_score, new_20s_best=result["campbell"]["best"],
             new_20s_median=result["campbell"]["median"], verified_ranking=result["ranks"],
             raw_trials="comparison.json", report_sha256=result["report_sha256"]))


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="sweep":
        tune()
    elif mode=="profile":
        profiles(args[0],int(args[1]),int(args[2]),bool(int(args[3])))
    elif mode=="campaign":
        campaign(args[0],int(args[1]),int(args[2]),bool(int(args[3])),int(args[4]))
    elif mode=="score":
        score()
