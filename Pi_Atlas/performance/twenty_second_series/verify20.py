"""Verify every completed trial and rank by the actual decimal prefix received."""
import json
from pathlib import Path
import statistics

ROOT=Path(__file__).resolve().parent
PERF=ROOT.parent
from series import save,sha
from proof import bounded_chudnovsky,certify,crosscheck,decimal_score,load_bounds,load_value,store_bounds
from flint import ctx


def read(path):
    return json.loads(path.read_bytes())


def main():
    out=ROOT/"results"
    config=read(ROOT/"plan.json")
    assert config["source_sha256"]==sha(ROOT/"series.py") and config["engine_sha256"]==sha(Path(config["engine"]))
    catalogue={entry["id"]:entry for entry in read(PERF.parent/"catalogue.json")["entries"]}
    certs={}
    groups={}
    for ident,plan in config["plans"].items():
        folder=out/ident
        rows=[read(folder/f"trial-{i:02d}.json") for i in range(1,config["repeats"]+1)]
        for i,row in enumerate(rows,1):
            assert row["trial"]==i and row["id"]==ident and row["observed_exit_code"]==-15
            assert row["kill_requested_ns"]>=row["budget_ns"]==20_000_000_000==row["deadline_qpc_ns"]-row["window_start_qpc_ns"]
            assert all(0<c["received_ns"]<=row["budget_ns"] for c in row["checkpoints"])
            if row["checkpoint_count"]==0:
                assert row["status"]=="no checkpoint"
                continue
            last=row["checkpoints"][-1]
            assert last["received_ns"]==row["last_report_ns"] and last["steps"]==row["steps"] and last["work"]==row["work"]
            key=row["certificate_sha256"]
            certs[key]=(folder/(key+".bin"),row["working_dps"]+48)
            assert (folder/f'trial-{i:02d}-{len(row["checkpoints"])-1}.log').is_file()
        groups[ident]=rows
    windows=sorted((r["window_start_qpc_ns"],r["deadline_qpc_ns"]) for rows in groups.values() for r in rows)
    assert len(windows)==30 and all(a[1]<=b[0] for a,b in zip(windows,windows[1:]))
    digits=max(d for _,d in certs.values())
    print("Calculating the post-clock reference",digits,"decimal places",flush=True)
    ctx.threads=16
    checks={}
    reference_places=crosscheck(config["engine"],digits,out)
    cache=out/"certified-sum.bin"
    if not cache.exists():
        store_bounds(cache,bounded_chudnovsky(4*reference_places+384))
    pi=certify(load_value(out/"crosscheck.bin"),reference_places,load_bounds(cache))
    print("Reference certified. Checking decimal floors.",flush=True)
    reference_sha=sha(out/"crosscheck.bin")
    for key,(path,d) in certs.items():
        assert sha(path)==key
        witness_file=path.parent/"decimal-witness.json"
        witness=read(witness_file) if witness_file.exists() else {}
        if (witness.get("reference_sha256")==reference_sha and witness.get("certificate_sha256")==key
                and witness.get("radius_hex_ulps")==4 and witness["score"]["verification_places"]==d):
            checks[key]=witness["score"]
        else:
            checks[key]=decimal_score(path,d,pi)
        print("Verified",checks[key],flush=True)
    summaries=[]
    for ident,rows in groups.items():
        plan=config["plans"][ident]
        entry=catalogue[ident]
        scores=[]
        for row in rows:
            if row["checkpoint_count"]:
                row.update(checks[row["certificate_sha256"]])
            scores.append(row["matching_digits"])
            save(out/ident/f'trial-{row["trial"]:02d}.json',row)
        target=plan["schedule"][-1]
        times=[r["last_report_ns"]/1e9 for r in rows if r["last_report_ns"] is not None]
        winning=rows[scores.index(max(scores))]
        rate=entry["asymptotic_digits_per_step"]
        summaries.append(dict(id=ident,name=entry["name"],best=max(scores),median=statistics.median(scores),
             minimum=min(scores),scores=scores,mean_correct_digits_per_second=statistics.mean(scores)/20,
             measured_engine_terms=[r.get("steps",0) for r in rows],
             engine_step_unit="pairs of series terms" if plan["variant"]=="paired" else "series terms",
             estimated_original_terms_for_best=round(max(scores)/rate),digits_per_original_term=rate,
             checkpoint_hex_places=target,target_receipts=sum(r.get("work",0)>=target for r in rows),
             receipt_seconds=times,median_receipt_seconds=statistics.median(times) if times else None,
             first_mismatch_position=winning.get("first_mismatch_position"),candidate_digit=winning.get("candidate_digit"),
             pi_digit=winning.get("pi_digit"),variant=plan["variant"],threading=plan["mode"]))
    summaries.sort(key=lambda r:(r["best"],r["median"]),reverse=True)
    report=PERF.parent.parent/"Pi_Atlas_Report.pdf"
    assert sha(report)==config["report_sha256"]==read(PERF/"ten_second_results/published.json")["output_sha256"][report.name]
    result=dict(cpu=config["cpu"],seconds_per_trial=20,trials_per_formula=10,
        ranking="Most matching decimal places after the point in a complete packet received by 20 seconds",
        ranks=summaries,verification="Exact integer bounds for the Chudnovsky sum and its alternating remainder; independently generated Chudnovsky and Ramanujan references; exact decimal first-mismatch test",
        reference_hex_places=reference_places,certified_reference_radius_hex_ulps=4,
        sum_bounds_sha256=sha(cache),reference_sha256=reference_sha,report_sha256=sha(report))
    save(out/"comparison.json",result)
    for i,r in enumerate(summaries,1):
        print(i,r["id"],r["best"],r["median"],r["target_receipts"],flush=True)


if __name__=="__main__":
    main()
