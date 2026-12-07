"""Post-clock validation of the actual dyadics against Arb, Chudnovsky and Campbell's tail."""
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
PERF = ROOT.parent
sys.path[:0] = [str(PERF/"campbell"),str(PERF)]
from check_formula import paper_coefficients
from benchmark import scaled_floor
from ten_verify import decode
from flint import arb, ctx, fmpz


def read(p):
    return json.loads(p.read_bytes())


def save(p,obj):
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2)+"\n",encoding="utf8")
    tmp.replace(p)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def chudnovsky(exe, digits, out):
    places = math.ceil((digits+160)/math.log10(16))
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        command = [exe,"pause:0","skip-warnings","custom","pi","-algorithm:0",f"-hex:{places}",
                   "-o",tmp,"-od:1","-compress:0","-verify:0","-mode:ram"]
        with (out/"reference-chudnovsky.log").open("wb") as log:
            subprocess.run(command,cwd=tmp,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,
                           creationflags=subprocess.CREATE_NO_WINDOW,check=True)
        with (Path(tmp)/"Pi - Hex - Chudnovsky.txt").open("rb") as f:
            assert f.read(2)==b"3."
            frac = f.read()
        assert len(frac)==places
        m = (3<<(4*places)) + int(frac,16)
        return fmpz(m), -4*places


def score(raw,n,digits,pi):
    m,e = decode(raw)
    places = digits+48
    with ctx.workdps(places+80):
        value = arb((m,e))
        delta = value-pi
        five = fmpz(5)**places
        # Exact value * 10^places = (m * 5^places) * 2^(e+places).
        actual = scaled_floor(m,e+places,five)
        interval = pi*arb((five,places))
        ref = interval.floor().unique_fmpz()
        if ref is None or actual==ref:
            raise ArithmeticError("Reference enclosure or first mismatch unresolved")
        # The integer part and all equal leading fractional places are compared
        # simultaneously by the exact quotients. Then compare the next digit.
        lost = len(str(abs(actual-ref)))
        factor = fmpz(10)**lost
        while actual//factor != ref//factor:
            factor *= 10
            lost += 1
        next_factor = factor//10
        a_digit, p_digit = (int((x//next_factor)%10) for x in (actual,ref))
        assert a_digit != p_digit and 0 < lost < places and 3 <= value < 4
    with ctx.workdps(650):
        a,b,z = paper_coefficients()
        log_c = arb(6*n+1).lgamma()-arb(3*n+1).lgamma()-3*arb(n+1).lgamma()
        first = log_c.exp()*(z/1728)**n*(a+b*n)
        bound = first.abs_upper()*2*abs(z)/(1-2*abs(z))
        tail = arb(first.mid(),first.rad()+bound)
        p = arb.pi()
        predicted = p*p*tail/(1-p*tail)
        relative = abs(delta/predicted-1)
        assert relative < arb(10)**-32, (n,relative)
    return dict(matching_digits=places-lost,integer_part_matches=True,verification_places=places,
                first_mismatch_place=places-lost+1,candidate_mismatch_digit=a_digit,pi_mismatch_digit=p_digit,
                finite_tail_relative_error_upper=float(relative.abs_upper()))


def verify(out):
    config = read(out/"configuration.json")
    rows = [read(out/f"trial-{i:02d}.json") for i in range(1,11)]
    audit = ROOT/"full-profile"
    profile = read(audit/"profile.json")
    assert config["repeats"] == len(rows) and len({r["window_start_qpc_ns"] for r in rows})==10
    full = profile["certificate_sha256"]
    entries = {}
    checks = {}
    if (audit/"verified.json").exists():
        previous = read(audit/"verified.json")
        assert previous["certificate_sha256"]==full==sha(audit/"checkpoint.bin")
        checks[full] = previous
    else:
        entries[full] = (audit/"checkpoint.bin",profile["terms"],profile["working_dps"])
    for row in rows:
        key = row["certificate_sha256"]
        entries[key] = (out/"certificates"/(key+".bin"),row["steps"],row["working_dps"])
    digits = max(v[2] for v in entries.values())
    ctx.threads = 32
    print("Independent Chudnovsky calculation",flush=True)
    assert sha(Path(config["exe"]))==config["exe_sha256"]
    cm,ce = chudnovsky(config["exe"],digits,out)
    print("Certified Arb pi enclosure",flush=True)
    with ctx.workdps(digits+300):
        pi = arb.pi()
        error = abs(pi-arb((cm,ce)))
        assert error < arb((1,ce)), "Independent reference differs by at least one hexadecimal ulp"
    for key,(path,n,d) in entries.items():
        print("Scoring",n,"terms",flush=True)
        assert sha(path)==key
        checks[key] = score(path.read_bytes(),n,d,pi)
        if key==full:
            save(audit/"verified.json",dict(certificate_sha256=key,terms=n,**checks[key]))
        print(checks[key],flush=True)
    for row in rows:
        row.update(checks[row["certificate_sha256"]])
        save(out/f'trial-{row["trial"]:02d}.json',row)
    scores = [r["matching_digits"] for r in rows]
    ref_path = PERF/"chudnovsky/y-results/summary.json"
    ref = read(ref_path)["ycruncher"]
    old_path = PERF/"campbell_zen4/results/summary.json"
    old = read(old_path)
    assert ref["scores"]==[288988796]*10 and old["scores"]==[132330972]*10
    report = PERF.parent.parent/"Pi_Atlas_Report.pdf"
    report_sha = sha(report)
    assert report_sha==read(PERF/"ten_second_results/published.json")["output_sha256"][report.name]
    result = dict(cpu=config["cpu"],trials=len(rows),seconds_per_trial=10,scores=scores,best=max(scores),
                  median=statistics.median(scores),mean_correct_digits_per_second=statistics.mean(scores)/10,
                  terms_represented=[r["steps"] for r in rows],receipt_seconds=[r["last_report_ns"]/1e9 for r in rows],
                  physical_cores_observed=[r["main_target_core_audit"]["cores_with_measured_cpu"] for r in rows],
                  full_profile_terms=profile["terms"],full_profile_score=checks[full]["matching_digits"],
                  full_profile_receipt_seconds=profile["times"]["received"],reference_digits=ref["best"],
                  digits_short=ref["best"]-max(scores),reference_to_best_ratio=ref["best"]/max(scores),
                  beat_reference=max(scores)>ref["best"],previous_campbell_digits=old["best"],
                  gain_over_previous_percent=100*(max(scores)/old["best"]-1),
                  reference_sha256=sha(ref_path),previous_campbell_sha256=sha(old_path),
                  verification="Arb pi interval, independent y-cruncher Chudnovsky within one hexadecimal ulp, exact first-mismatch and Campbell finite-tail checks",
                  independent_reference_hex_places=-ce//4,report_pdf_sha256=report_sha)
    save(out/"summary.json",result)
    print(json.dumps(result),flush=True)


if __name__=="__main__":
    verify(ROOT/sys.argv[1])
