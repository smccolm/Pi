"""Score the completed ten-second windows after both benchmark blocks have ended."""
import json
from pathlib import Path
import statistics
import sys

ROOT = Path(__file__).resolve().parent
PERF = ROOT.parent
sys.path.insert(0,str(PERF/"campbell_profile"))
from verify import chudnovsky, read, save, sha
from benchmark import scaled_floor
from ten_verify import decode
from flint import arb, ctx, fmpz


def score_dyadic(path,places,pi):
    with ctx.workdps(places+80):
        m,e=decode(path.read_bytes())
        five=fmpz(5)**places
        actual=scaled_floor(m,e+places,five)
        certified=(pi*arb((five,places))).floor().unique_fmpz()
        if certified is None or actual==certified:
            raise ArithmeticError("Cannot establish first mismatch")
        lost=len(str(abs(actual-certified)))
        factor=fmpz(10)**lost
        while actual//factor!=certified//factor:
            factor*=10
            lost+=1
        next_place=factor//10
        a,b=(int(x//next_place%10) for x in (actual,certified))
        assert 0<lost<places and a!=b and 3<=arb((m,e))<4
        return dict(matching_digits=places-lost,first_mismatch_position=places-lost+1,
                    candidate_digit=a,pi_digit=b,verification_places=places)


def main():
    out=ROOT/"results"
    groups={}
    certificates={}
    for ident in ("PI-HYP-017","PI-ITR-002"):
        folder=out/ident
        cfg=read(folder/"config.json")
        assert cfg["repeats"]==10 and cfg["runner_sha256"]==sha(ROOT/"bench.py")
        baseline=PERF/"ten_second_results"/(ident+".json")
        assert cfg["baseline_sha256"]==sha(baseline)
        rows=[read(folder/f"trial-{i:02d}.json") for i in range(1,11)]
        for row in rows:
            key=row["certificate_sha256"]
            certificates[key]=(folder/(key+".bin"),row["working_dps"]+48)
            assert row["budget_ns"]==row["deadline_qpc_ns"]-row["window_start_qpc_ns"]==10_000_000_000
            assert row["kill_requested_ns"]>=row["budget_ns"]>=row["last_report_ns"]>0
        groups[ident]=(cfg,read(baseline),rows)
    windows=sorted((r["window_start_qpc_ns"],r["deadline_qpc_ns"]) for _,_,rows in groups.values() for r in rows)
    assert all(x[1]<=y[0] for x,y in zip(windows,windows[1:]))
    digits=max(p for _,p in certificates.values())
    ctx.threads=32
    exe=read(PERF/"campbell_zen4/results/configuration.json")["exe"]
    assert all(sha(Path(exe))==cfg["solver_sha256"] for cfg,_,_ in groups.values())
    print("Calculating independent Chudnovsky and certified Arb references",flush=True)
    m,e=chudnovsky(exe,digits,out)
    with ctx.workdps(digits+300):
        pi=arb.pi()
        assert abs(pi-arb((m,e)))<arb((1,e))
    memo={}
    for key,(path,places) in certificates.items():
        assert sha(path)==key
        memo[key]=score_dyadic(path,places,pi)
        print(places,memo[key],flush=True)
    summary={}
    for ident,(cfg,baseline,rows) in groups.items():
        folder=out/ident
        for row in rows:
            row.update(memo[row["certificate_sha256"]])
            save(folder/f'trial-{row["trial"]:02d}.json',row)
        scores=[r["matching_digits"] for r in rows]
        median=statistics.median(scores)
        summary[ident]=dict(name=baseline["name"],historical_best=baseline["best"],historical_median=baseline["median"],
              scores=scores,median=median,best=max(scores),minimum=min(scores),median_ratio=median/baseline["median"],
              best_ratio=max(scores)/baseline["best"],mean_correct_digits_per_second=statistics.mean(scores)/10,
              target_hex_places=cfg["target_hex_places"],target_receipts=sum(r["work"]>=cfg["target_hex_places"] for r in rows),
              measured_steps=[r["steps"] for r in rows],last_receipt_seconds=[r["last_report_ns"]/1e9 for r in rows])
    historical=PERF/"chudnovsky/y-results"
    control=[read(historical/f"{i:02d}-ycruncher.json") for i in range(1,11)]
    report=PERF.parent.parent/"Pi_Atlas_Report.pdf"
    assert sha(report)==read(PERF/"ten_second_results/published.json")["output_sha256"][report.name]
    save(out/"comparison.json",dict(cpu=read(PERF/"campbell_zen4/results/configuration.json")["cpu"],
         budget_seconds=10,trials_per_formula=10,verified_reference_hex_places=-e//4,formulas=summary,
         historical_chudnovsky=dict(scores=[r["matching_digits"] for r in control],
              hex_places=[r["work"] for r in control],median_receipt_seconds=statistics.median(r["last_report_ns"] for r in control)/1e9,
              configuration_sha256=sha(historical/"configuration.json")),
         comparison_basis="Historical Atlas ten-run distribution versus fresh ten hard-cutoff windows",
         verification="Arb interval and independent y-cruncher Chudnovsky, exact integer first-mismatch check",
         report_sha256=sha(report)))
    print(json.dumps(summary),flush=True)


if __name__=="__main__":
    main()
