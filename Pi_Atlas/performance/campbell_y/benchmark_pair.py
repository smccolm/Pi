"""Alternate fresh ten-second trials; retain solver logs and exact scored checkpoints."""
import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import statistics
import tempfile
import winreg

from solver import BASE, EXE, HERE, RATES, checkpoints
import cutoff
from flint import ctx
from ten_verify import decode, encode, score

BUDGET = 10_000_000_000


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save(path, obj):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf8")
    temp.replace(path)


def run(out, sizes, widths, repeats):
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    certs = out / "certificates"
    certs.mkdir(exist_ok=True)
    engine_hash = digest(EXE)
    assert engine_hash == json.loads(BASE.read_bytes())["solver_sha256"]
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                        r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
        cpu = winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    plans = {name: dict(backend="native", workers=32, implementation="y-cruncher Zen 4 finite expression",
                        width=width, schedule=[max(16, n//16), n], stride=max(32, n//16))
             for name, width, n in zip(RATES, widths, sizes)}
    sources = [HERE / name for name in ("expression.py", "solver.py", "benchmark_pair.py")]
    sources += [HERE.parent / name for name in ("cutoff.py", "ten_verify.py", "campbell/formula.py",
                                                 "chudnovsky/external.py")]
    config = dict(cpu=cpu, exe=str(EXE), solver_sha256=engine_hash, budget_ns=BUDGET, repeats=repeats,
                  plans=plans, sources={str(p.relative_to(HERE.parent)): digest(p) for p in sources},
                  score="Matching consecutive decimal places after the decimal point in the last on-time dyadic.")
    manifest = out / "configuration.json"
    if manifest.exists() and json.loads(manifest.read_bytes()) != config:
        raise ValueError("Configuration changed. Choose a separate results directory.")
    save(manifest, config)
    def retain(value, _):
        raw = encode(value)
        key = hashlib.sha256(raw).hexdigest()
        path = certs / (key + ".bin")
        if not path.exists():
            path.write_bytes(raw)
        return dict(certificate_sha256=key)

    rows = []
    for i in range(1, repeats + 1):
        # Balance first/second position within pairs, for even numbers of pairs.
        order = list(plans) if i % 2 else list(reversed(plans))
        for name in order:
            path = out / f"{i:02d}-{name}.json"
            if path.exists():
                row = json.loads(path.read_bytes())
            else:
                logs = out / f"{i:02d}-{name}-logs"
                logs.mkdir(exist_ok=True)
                started = datetime.now(timezone.utc).isoformat()
                with tempfile.TemporaryDirectory(dir=out) as scratch:
                    plan = dict(plans[name], scratch=scratch, logs=str(logs))
                    row = cutoff.timed(name, plan, "fresh-targets", BUDGET, checkpoint_fn=checkpoints,
                                       verifier=retain)
                    for index, checkpoint in enumerate(row["checkpoints"]):
                        cfg = Path(scratch) / str(index) / "finite.cfg"
                        checkpoint["formula_file_sha256"] = digest(cfg)
                        archive = out / f'{name}-{checkpoint["steps"]}-terms.cfg.gz'
                        if not archive.exists():
                            archive.write_bytes(gzip.compress(cfg.read_bytes(), compresslevel=6, mtime=0))
                row.update(trial=i, started_utc=started)
                # Child solver CPU use is outside the controller's process CPU counter.
                row.pop("cpu_seconds")
                row.pop("average_cpu_cores")
                save(path, row)
                for log in logs.glob("*.txt"):
                    packed = gzip.compress(log.read_bytes(), compresslevel=2, mtime=0)
                    log.with_suffix(".txt.gz").write_bytes(packed)
                    log.unlink()
            assert row["deadline_qpc_ns"]-row["window_start_qpc_ns"] == BUDGET <= row["kill_requested_ns"]
            assert row["observed_exit_code"] == -15
            assert all(0 < c["received_ns"] <= BUDGET for c in row["checkpoints"])
            assert not rows or rows[-1]["deadline_qpc_ns"] <= row["window_start_qpc_ns"]
            rows.append(row)
            print(name, i, row.get("steps", 0), "terms", (row.get("last_report_ns") or 0)/1e9, flush=True)

    ctx.threads = 32
    memo = {}
    for row in rows:
        if row["checkpoint_count"] == 0:
            continue
        key = row["certificate_sha256"]
        raw = (certs / (key + ".bin")).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == key
        if key not in memo:
            m, e = decode(raw)
            memo[key] = score(m, e, row["working_dps"])
        row.update(memo[key])
        assert row["integer_part_matches"]
        assert row["candidate_mismatch_digit"] != row["pi_mismatch_digit"]
        save(out / f'{row["trial"]:02d}-{row["id"]}.json', row)
    summary = {}
    for name in plans:
        rr = [r for r in rows if r["id"] == name]
        scores = [r["matching_digits"] for r in rr]
        summary[name] = dict(scores=scores, terms=[r.get("steps", 0) for r in rr],
                             receipt_seconds=[(r.get("last_report_ns") or 0)/1e9 for r in rr],
                             median=statistics.median(scores), best=max(scores),
                             mean_digits_per_second=statistics.mean(scores)/10)
    save(out / "summary.json", summary)
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sizes", type=int, nargs=2, required=True, metavar=("CAMPBELL", "CHUDNOVSKY"))
    parser.add_argument("--widths", type=int, nargs=2, default=[4,8])
    parser.add_argument("--repeats", type=int, default=10)
    args = parser.parse_args()
    if min(*args.sizes, *args.widths, args.repeats) < 1:
        parser.error("positive sizes, widths, and repeat count required")
    run(args.out, args.sizes, args.widths, args.repeats)
