"""Audit the 20 cutoff records and compare their scores to the recorded baselines."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import statistics
import sys

HERE = Path(__file__).resolve().parent
PERF = HERE.parent
sys.path[:0] = [str(PERF / "campbell"), str(PERF)]
from kernel import finite
from flint import arb, ctx
from ten_verify import decode, score


def read(path):
    return json.loads(path.read_bytes())


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def chudnovsky_reference(n):
    """Independent exact-integer binary split with the rational argument folded in."""
    def split(lo, hi):
        if hi == lo + 1:
            if lo == 0:
                return 1, 1, 13591409
            p = (6*lo-5)*(2*lo-1)*(6*lo-1)
            q = lo**3 * (640320**3 // 24)
            t = p*(13591409 + 545140134*lo)
            return p, q, -t if lo % 2 else t
        middle = (lo + hi) // 2
        pl, ql, tl = split(lo, middle)
        pr, qr, tr = split(middle, hi)
        return pl*pr, ql*qr, tl*qr + pl*tr
    _, q, t = split(0, n)
    return (426880 * arb(10005).sqrt() * arb(q)) / arb(t)


def solver_stats(log):
    assert b"Windows/22-ZN4 ~ Kizuna => Kizuna" in log
    assert b"AMD Ryzen 9 7950X" in log
    labels = dict(solver_computation_seconds=b"Total Computation Time",
                  cpu_utilization_percent=b"CPU Utilization",
                  multicore_efficiency_percent=b"Multi-core Efficiency")
    return {k: float(re.search(label + rb":\s*([\d.]+)", log)[1]) for k, label in labels.items()}


def audit(out):
    config = read(out / "configuration.json")
    summary = read(out / "summary.json")
    b = config["budget_ns"]
    ctx.threads = 32
    rows = []
    checked = {}
    stats = {}
    for name, data in summary.items():
        assert config["repeats"] == len(data["scores"]) == 10
        for i, count in enumerate(data["scores"], 1):
            row = read(out / f"{i:02d}-{name}.json")
            assert row["trial"] == i and row["id"] == name
            assert row["deadline_qpc_ns"] - row["window_start_qpc_ns"] == b == 10**10
            assert row["observed_exit_code"] == -15 and row["kill_requested_ns"] >= b
            rows.append(row)
            for j, c in enumerate(row["checkpoints"]):
                assert 0 < c["received_ns"] <= b
                cfg = gzip.decompress((out / f'{name}-{c["steps"]}-terms.cfg.gz').read_bytes())
                assert sha(cfg) == c["formula_file_sha256"]
                assert b"SeriesHypergeometric" not in cfg and b"{Pi :" not in cfg
                log = gzip.decompress((out / f"{i:02d}-{name}-logs/{j}.txt.gz").read_bytes())
                assert b"Algorithm:  " + name.encode() + b" finite expression" in log
                assert b"32 / ? / 32" in log
            stats.setdefault(name, []).append(solver_stats(log))
            last = row["checkpoints"][-1]
            assert last["received_ns"] == row["last_report_ns"] and last["steps"] == row["steps"]
            key = row["certificate_sha256"]
            raw = (out / "certificates" / (key + ".bin")).read_bytes()
            assert sha(raw) == key
            if key not in checked:
                m, e = decode(raw)
                measured = score(m, e, row["working_dps"])
                n = row["steps"]
                with ctx.workprec(4*last["work"] + 512):
                    candidate = arb((m, e))
                    ref = (finite(n, workers=32, block=12, groups=64)[0]
                           if name == "Campbell" else chudnovsky_reference(n))
                    ulp = arb((1, -4*last["work"]))
                    # Demand agreement with this finite sum through its printed
                    # hexadecimal precision, including its diverging tail from pi.
                    assert abs(ref-candidate) < ulp, (name, n, (ref-candidate)/ulp)
                    assert abs(ref-arb.pi()) > 100*ulp
                checked[key] = dict(name=name, terms=n, hex_places=last["work"], **measured)
            assert checked[key]["matching_digits"] == count == row["matching_digits"]
    rows.sort(key=lambda r: r["window_start_qpc_ns"])
    assert all(a["deadline_qpc_ns"] <= z["window_start_qpc_ns"] for a, z in zip(rows, rows[1:]))
    old = read(PERF / "chudnovsky/y-results/summary.json")["ycruncher"]["scores"]
    stats["builtin_chudnovsky"] = []
    for i in range(1, 11):
        folder = PERF / "chudnovsky/y-results"
        r = read(folder / f"{i:02d}-ycruncher.json")
        log = (folder / f'logs-{i:02d}/{len(r["checkpoints"])-1}.txt').read_bytes()
        stats["builtin_chudnovsky"].append(solver_stats(log))
    c_chud = read(PERF / "chudnovsky/paired-results/summary.json")["candidate"]["scores"]
    c_camp = read(PERF / "campbell/results/summary.json")["scores"]
    assert len(old) == len(c_chud) == len(c_camp) == 10
    builtin, custom_c_chud, custom_c_camp = map(statistics.median, [old, c_chud, c_camp])
    ycamp, ychud = (summary[name]["median"] for name in ("Campbell", "Chudnovsky"))
    report_sha = sha((PERF.parent.parent / "Pi_Atlas_Report.pdf").read_bytes())
    assert report_sha == read(PERF / "ten_second_results/published.json")["output_sha256"]["Pi_Atlas_Report.pdf"]
    result = dict(metric="Median verified decimal places in ten ten-second windows per implementation",
                  cpu=config["cpu"], solver_sha256=config["solver_sha256"],
                  y_custom=summary, original_scores=dict(chudnovsky_y_builtin=old, chudnovsky_c=c_chud,
                                                        campbell_c=c_camp),
                  median_ratios=dict(original_gap=builtin/custom_c_camp,
                                     campbell_over_chudnovsky_matched_expression=ycamp/ychud,
                                     builtin_chudnovsky_over_custom_expression_campbell=builtin/ycamp,
                                     builtin_chudnovsky_over_custom_expression_chudnovsky=builtin/ychud,
                                     c_campbell_over_custom_expression_campbell=custom_c_camp/ycamp,
                                     c_chudnovsky_over_c_campbell=custom_c_chud/custom_c_camp,
                                     builtin_chudnovsky_over_c_chudnovsky=builtin/custom_c_chud),
                  median_solver_log_stats={name: {k: statistics.median(t[k] for t in trials)
                                           for k in trials[0]} for name, trials in stats.items()},
                  finite_sum_checks=checked, report_pdf_sha256=report_sha)
    (out / "comparison.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print(json.dumps(result["median_ratios"], indent=2))


if __name__ == "__main__":
    audit(HERE / "results")
