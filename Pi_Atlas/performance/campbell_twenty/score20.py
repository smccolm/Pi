"""Score Campbell's received dyadics against the certified 20-second study reference."""
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys

ROOT=Path(__file__).resolve().parent
PERF=ROOT.parent
PEERS=PERF/"twenty_second_series"
sys.path[:0]=[str(PERF/"campbell"),str(PERF),str(PEERS)]
from check_formula import paper_coefficients
from proof import decimal_score,load_value,proposed_bounds,trim
from flint import arb,ctx,fmpz


def read(path):
    return json.loads(path.read_bytes())


def save(path,data):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2)+"\n",encoding="utf8")
    tmp.replace(path)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def check_finite(path,n,digits,bounds):
    # Subtract the large integers first. The small difference can then be
    # checked at modest relative precision, including its sign.
    m,me=load_value(path)
    lo,hi,e=bounds
    bits=math.ceil((digits+100)*math.log2(10))
    (lo,le),(hi,he)=trim(lo,e,bits,False),trim(hi,e,bits,True)
    assert le==he
    common=min(me,le)
    mid=m<<(me-common)
    low=mid-(hi<<(le-common))
    high=mid-(lo<<(le-common))
    with ctx.workdps(650):
        delta=arb((low,common)).union(arb((high,common)))
        a,b,z=paper_coefficients()
        # Exact combinatorial factor and independently evaluated paper coefficients.
        c=fmpz.bin_uiui(6*n,3*n)*fmpz.bin_uiui(3*n,n)*fmpz.bin_uiui(2*n,n)
        first=arb(c)*(z/1728)**n*(a+b*n)
        rest=first.abs_upper()*2*abs(z)/(1-2*abs(z))
        tail=arb(first.mid(),first.rad()+rest)
        p=arb.pi()
        expected=p*p*tail/(1-p*tail)
        rel=abs(delta/expected-1)
        if not rel<arb(10)**-32:
            raise ArithmeticError(("Incorrect finite series tail",n,rel))
        return float(rel.abs_upper())


def main():
    out=ROOT/"results"
    baseline=PEERS/"results"
    cfg=read(ROOT/"settings.json")
    comp=read(baseline/"comparison.json")
    assert sha(baseline/"comparison.json")==cfg["peers_sha256"]
    assert comp["seconds_per_trial"]==20 and comp["trials_per_formula"]==cfg["repeats"]==10
    assert cfg["cpu"]==comp["cpu"] and cfg["budget_ns"]==20_000_000_000
    assert all(sha(PERF/name)==digest for name,digest in cfg["sources"].items())
    assert sha(Path(cfg["engine"]))==cfg["engine_sha256"]==read(PEERS/"plan.json")["engine_sha256"]
    info=read(baseline/"crosscheck.json")
    assert set(info["formula_sha256"].values())=={comp["reference_sha256"]}=={sha(baseline/"crosscheck.bin")}
    assert sha(baseline/"certified-sum.bin")==comp["sum_bounds_sha256"]
    assert info["hex_places"]==comp["reference_hex_places"] and comp["certified_reference_radius_hex_ulps"]==4
    bounds=proposed_bounds(load_value(baseline/"crosscheck.bin"),info["hex_places"])
    ctx.threads=16
    rows=[]
    verified={}
    previous=0
    for i in range(1,11):
        filepath=out/f"trial-{i:02d}.json"
        r=read(filepath)
        assert r["trial"]==i and r["plan"]==cfg["plan"] and r["observed_exit_code"]==-15
        assert r["window_start_qpc_ns"]>=previous
        previous=r["deadline_qpc_ns"]
        assert r["kill_requested_ns"]>=r["budget_ns"]==previous-r["window_start_qpc_ns"]==cfg["budget_ns"]
        assert len(r["checkpoints"])==r["checkpoint_count"]
        assert all(0<c["received_ns"]<=r["budget_ns"] for c in r["checkpoints"])
        if not r["checkpoint_count"]:
            assert r["matching_digits"]==0
        else:
            last=r["checkpoints"][-1]
            assert (last["received_ns"],last["steps"],last["work"])==(r["last_report_ns"],r["steps"],r["work"])
            for ck in r["checkpoints"][1:]:
                assert sha(out/f'campbell-{ck["steps"]}.cfg')==ck["formula_sha256"]
                assert b"Campbell 13260 elliptic finite sum" in (out/ck["solver_log"]).read_bytes()
            key=r["certificate_sha256"]
            if key not in verified:
                dyadic=out/(key+".bin")
                assert sha(dyadic)==key
                places=r["working_dps"]+48
                assert places+100<info["hex_places"]*math.log10(16)
                v=decimal_score(dyadic,places,bounds)
                v["finite_tail_relative_error_upper"]=check_finite(dyadic,r["steps"],r["working_dps"],bounds)
                verified[key]=v
                print("Verified",r["steps"],v,flush=True)
            r.update(verified[key])
        save(filepath,r)
        rows.append(r)
    scores=[r["matching_digits"] for r in rows]
    best=max(scores)
    receipts=[r["last_report_ns"]/1e9 for r in rows if r["last_report_ns"] is not None]
    target=cfg["plan"]["target"]
    rate=153.87322225539356
    camp=dict(id="Campbell-13260",name="Campbell’s 153-digit-per-term series",best=best,
              median=statistics.median(scores),minimum=min(scores),scores=scores,
              mean_correct_digits_per_second=statistics.mean(scores)/20,median_receipt_seconds=statistics.median(receipts),
              receipt_seconds=receipts,estimated_original_terms_for_best=round(best/rate),
              finite_terms_represented=[r.get("steps",0) for r in rows],
              elliptic_updates=[r.get("work",0) for r in rows],digits_per_original_term=rate,
              seed_terms=cfg["plan"]["seed_terms"],target_terms=target,
              target_receipts=sum(r.get("steps",0)>=target for r in rows),
              physical_cores_observed=[r["core_evidence"]["cores_with_measured_cpu"] for r in rows],
              settings=cfg["plan"],certificates=verified)
    assert all(x==16 for x in camp["physical_cores_observed"])
    peers={r["id"]:r for r in comp["ranks"]}
    assert set(peers)=={"PI-HYP-017","PI-HYP-018","PI-HYP-012"}
    ranks=sorted([*peers.values(),camp],key=lambda r:(r["best"],r["median"]),reverse=True)
    report=PERF.parent.parent/"Pi_Atlas_Report.pdf"
    assert sha(report)==cfg["report_sha256"]==comp["report_sha256"]
    rank=next(i for i,r in enumerate(ranks,1) if r["id"]==camp["id"])
    save(out/"comparison.json",dict(cpu=cfg["cpu"],seconds_per_trial=20,trials_per_formula=10,
        ranking=comp["ranking"],campbell_rank=rank,campbell=camp,
        ranks=[{k:r[k] for k in ("id","name","best","median","minimum","mean_correct_digits_per_second",
                               "median_receipt_seconds","target_receipts")} for r in ranks],
        peer_results_file=str(baseline/"comparison.json"),peer_results_sha256=cfg["peers_sha256"],
        certified_reference_sha256=comp["reference_sha256"],report_sha256=cfg["report_sha256"]))
    print("rank",rank,"of",len(ranks),"scores",dict(Counter(scores)),"receipts",receipts,flush=True)


if __name__=="__main__":
    main()
