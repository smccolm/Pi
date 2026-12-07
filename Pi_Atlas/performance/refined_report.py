"""Compose the full Atlas from the ten-second catalogue and verified Zen 4 trials."""
import hashlib
import json
import re
import shutil
import statistics
import subprocess
from pathlib import Path

from ten_report import DOC, raw_equation

PERF = Path(__file__).resolve().parent
PEER = PERF / "twenty_second_series" / "results"
CAMP = PERF / "campbell_landen_profile" / "results"
MASTER = "Pi_Atlas_Report"
CAMP_ID = "Campbell-13260"
CAMP_EQ = (r"\begin{gathered}\frac{1}{\pi}=\sum_{n=0}^{\infty}"
           r"\frac{(1/6)_n(1/2)_n(5/6)_n}{(n!)^3}(a+bn)z^n,\\"
           r"r=13260,\quad k=\lambda^*(r),\quad x=4k^2(1-k^2),\quad h=1-4x,\\"
           r"z=-27x/h^3,\quad b=\frac{(8x+1)\sqrt{r(1-x)}}{h^{3/2}},\\"
           r"a=\frac{2h\alpha(r)+(4x-1+\sqrt{1-x})\sqrt{r}}{2h^{3/2}}.\end{gathered}")


def read(path):
    return json.loads(path.read_bytes())


def load_results():
    comparison = read(CAMP / "comparison.json")
    peers = read(PEER / "comparison.json")
    profile = read(CAMP / "profile-comparison.json")
    assert hashlib.sha256((PEER / "comparison.json").read_bytes()).hexdigest() == comparison["peer_results_sha256"]
    assert comparison["certified_reference_sha256"] == peers["reference_sha256"]
    assert profile["verified_ranking"] == comparison["ranks"]
    assert comparison["seconds_per_trial"] == peers["seconds_per_trial"] == 20
    assert comparison["trials_per_formula"] == peers["trials_per_formula"] == 10
    catalog = {e["id"]: e for e in read(PERF.parent / "catalogue.json")["entries"]}
    records = {r["id"]: r for r in [*peers["ranks"], comparison["campbell"]]}
    rows = []
    for rank, summary in enumerate(comparison["ranks"], 1):
        ident = summary["id"]
        camp = ident == CAMP_ID
        r = records[ident]
        folder = CAMP if camp else PEER / ident
        trials = [read(folder / f"trial-{i:02d}.json") for i in range(1, 11)]
        scores = [t["matching_digits"] for t in trials]
        assert scores == r["scores"] == [summary["best"]] * 10
        assert statistics.mean(scores)/20 == summary["mean_correct_digits_per_second"]
        for i,t in enumerate(trials, 1):
            assert t["id"] == ident and t["trial"] == i and t["budget_ns"] == 20_000_000_000
            assert t["checkpoints"][-1]["received_ns"] == t["last_report_ns"] <= t["budget_ns"]
            assert t["last_report_ns"]/1e9 == r["receipt_seconds"][i-1]
            assert t["first_mismatch_position"] == t["matching_digits"]+1
        terms = r["finite_terms_represented"] if camp else r["measured_engine_terms"]
        assert terms == [t["steps"] for t in trials] == [terms[0]] * 10
        if camp:
            assert r["elliptic_updates"] == [t["work"] for t in trials] == [9]*10
        rows.append(dict(rank=rank, summary=r, trials=trials, terms=terms[0],
                         name="Campbell's 153-digit-per-term series" if camp else r["name"],
                         equation=CAMP_EQ if camp else catalog[ident]["latex"]))
    return rows, profile


def tabular(head, rows, columns):
    lines = [r"\begin{center}\begin{tabular*}{\linewidth}{@{}"+columns+r"@{}}\toprule",
             " & ".join(head)+r"\\\midrule"]
    lines.extend(" & ".join(row)+r"\\" for row in rows)
    return "\n".join([*lines,r"\bottomrule\end{tabular*}\end{center}"])


def card(row):
    r = row["summary"]
    ident = r["id"]
    name = row["name"]
    alg = {
        "PI-HYP-018": "The Zen 4 engine combines ranges of the factorial series by reduced-memory integer binary splitting, then performs a division, an inverse square root and a multiplication.",
        "PI-HYP-017": "The Zen 4 engine evaluates the 1103 series by reduced-memory integer binary splitting using the physical-core scheduler.",
        "PI-HYP-012": "The Zen 4 engine evaluates Ramanujan's alternating series by binary splitting, with one original term per recurrence index and physical-core scheduling.",
        CAMP_ID: "The Zen 4 engine applies unscaled quartic Landen updates, combines the accumulated corrections at the end and evaluates an even polynomial. A correction for the omitted tail recovers the targeted finite sum. The run used 28 scheduled tasks across 16 physical cores.",
    }[ident]
    definition = ("Nine quartic elliptic updates represent the indicated finite sum. The estimate counts original Campbell terms."
                  if ident == CAMP_ID else "Each measured step is an original series summand included in the scoring checkpoint.")
    source = (r"John M. Campbell, \emph{An extension of the Chudnovsky algorithm} (2024). Theorem 1 defines "
              r"\(\lambda^*(r)\) and \(\alpha(r)\) by radicals. \href{https://arxiv.org/html/2403.07291v1}{Paper and coefficient formulas.}"
              if ident == CAMP_ID else
              (r"\hyperref[src:S03]{S03, section 2.1.}" if ident == "PI-HYP-018" else
               r"\hyperref[src:S01]{S01, equation "+("44" if ident == "PI-HYP-017" else "39")+".}"))
    timing = r["receipt_seconds"]
    return "\n\n".join([
        r"\noindent\begin{minipage}{\linewidth}\smallskip"
        +rf"\pdfbookmark[2]{{{row['rank']}. {ident} {name}}}{{ref-card-{ident}}}"
        +rf"\hypertarget{{ref-{ident}}}{{}}{{\large\bfseries\color{{ink}}{row['rank']}. {ident}\quad {name}}}\par",
        r"\formula{"+row["equation"]+"}",r"{\small\bfseries Raw LaTeX}\par",raw_equation(row["equation"]),
        tabular(["Correct digits in 20 s","Mean digits/s","Measured terms","Estimated terms"],
                [[r"\textbf{"+v+"}" for v in
                  (f"{r['best']:,}",f"{r['mean_correct_digits_per_second']:,.2f}",f"{row['terms']:,}",f"{r['estimated_original_terms_for_best']:,}")]],
                r"l@{\extracolsep{\fill}}rrr"),
        rf"\textbf{{Scoring trials}}\quad All ten attained this score. The last complete result arrived at a median of {statistics.median(timing):.3f} s.\par",
        r"\textbf{Step definition}\quad "+definition+r"\par",
        r"\textbf{Algorithm}\quad "+alg+r"\par",
        rf"\textbf{{Convergence}}\quad {r['digits_per_original_term']:.4f} asymptotic decimal digits per original term.\par",
        r"{\small\textbf{Source}\quad "+source+r"\par}",
        r"\vspace{5pt}{\color{teal}\hrule}\end{minipage}\par"])


def trials_page(rows):
    ids = [row["summary"]["id"] for row in rows]
    scores = []
    for row in rows:
        t = row["trials"][0]
        scores.append([r"\hyperlink{ref-"+t["id"]+"}{"+t["id"]+"}",f"{t['matching_digits']:,}",
                       f"{t['first_mismatch_position']:,}",str(t["candidate_digit"]),str(t["pi_digit"])])
    times = [[str(i+1)]+[f"{row['trials'][i]['last_report_ns']/1e9:.3f}" for row in rows] for i in range(10)]
    return "\n\n".join([r"\clearpage\pdfbookmark[1]{Measurement and individual trials}{ref-trial-book}"
                        r"\hypertarget{ref-trials}{}\section*{Measurement and individual trials}",
        "Each formula ran ten times in a fresh, initialized worker on the AMD Ryzen 9 7950X. "
        "The controller used the Windows performance counter to enforce a 20.000-second window. "
        "Coefficient construction, arithmetic and delivery of the complete binary result were on the clock. "
        "At the deadline the controller terminated the worker and scored its last complete result received on time.",
        r"\subsection*{Verified decimal digits}",
        r"For each formula, trials 1 through 10 produced the same score. The first differing decimal digit locates the end of each verified prefix. Positions start at 1 after the decimal point.",
        tabular(["Formula","Digits in each trial","First difference","Output digit",r"\(\pi\) digit"],scores,r"l@{\extracolsep{\fill}}rrrr"),
        r"\subsection*{Time of the last complete result}",
        "Cells give seconds from the start of each trial. Each worker continued toward a larger result until cutoff. "
        "Mean digits per second divides the total correct digits across ten trials by 200 seconds.",
        tabular(["Trial",*ids],times,r"l@{\extracolsep{\fill}}rrrr"),
        r"\textbf{Verification}\quad After timing, the verifier compared each retained binary value against a certified interval for \(\pi\). "
        r"An exact bound on the Chudnovsky sum and its remainder certified the reference. Independent Chudnovsky and Ramanujan computations agreed. "
        r"For Campbell, a separate evaluation of the finite-series tail also checked the observed error.",
        r"\textbf{Step estimates}\quad The estimate is the correct-digit count divided by the asymptotic digits per term, rounded to the nearest integer. "
        r"The engine separately recorded the term count of the published result."])


def profile_page(profile):
    camp, chud = profile["optimized"], profile["matched_precision_chudnovsky"]
    c, h = camp["stages_seconds"], chud["stages_seconds"]
    series, = [op for op in chud["operations"] if op.startswith("Series CommonP2B3")]
    split_terms = re.search(r"([\d,]+) terms",series)[1]
    scores = {r["id"]:r["best"] for r in profile["verified_ranking"]}
    def row(name,a,b):
        return [name,f"{a:.2f}",r"---" if b is None else f"{b:.2f}"]
    stages = [row("Setup and memory allocation",c["formula_generation"]+c["launch_and_allocation"],h["formula_generation"]+h["launch_and_allocation"]),
              row("Algebraic starting values",c["algebraic_seed"],None),
              row("Elliptic updates or binary splitting",c["quartic_recurrence"],h["binary_splitting"]),
              row("Final arithmetic",c["terminal_and_final"],h["final_arithmetic"]),
              row("Write hexadecimal digits",c["write_hex"],h["write_hex"]),
              row(r"\textbf{Elapsed to complete hexadecimal output}",camp["time_to_hex_seconds"],chud["time_to_hex_seconds"])]
    return "\n\n".join([r"\clearpage\pdfbookmark[1]{Campbell and Chudnovsky at matched precision}{ref-prof-book}"
                         r"\hypertarget{ref-profile}{}\section*{Campbell and Chudnovsky at matched precision}",
        f"The two solvers were each profiled once at {profile['matched_hex_places']:,} hexadecimal places, about 289.3 million decimal places. "
        f"Campbell represented {profile['terms']:,} original terms. Chudnovsky combined {split_terms} terms. "
        "Both solvers ran to completion on the same Ryzen 9 7950X using y-cruncher v0.8.7 build 9547, with its Zen 4 Kizuna engine.",
        tabular(["Stage","Campbell (s)","Chudnovsky (s)"],stages,r"l@{\extracolsep{\fill}}rr"),
        "Times are wall-clock seconds. The total stops when hexadecimal output is complete. "
        "The scored trials also require delivery to the controller. Subsequent decimal conversion and solver shutdown fall outside this profile total.",
        r"\subsection*{Why the faster-converging series takes longer}",
        f"Campbell's nine quartic updates consumed {c['quartic_recurrence']:.2f} s. "
        f"The nine inverse fourth roots inside those updates took {camp['operations']['Radical x^(-1/4)...']['seconds']:.2f} s on their own. "
        f"Chudnovsky completed its entire binary-splitting sum in {h['binary_splitting']:.2f} s. "
        "Its implementation combines many small integer products in a tree before the final high-precision operations. "
        "Campbell's successive roots depend on the preceding update and run at the requested precision.",
        r"The convergence rates describe truncation error per original term. The 20-second scores also depend on the cost of those operations and on when the controller receives the result. "
        rf"At this profile target Campbell delivered {profile['optimized_profile_witness']['matching_digits']:,} correct decimal places. "
        rf"The scored Campbell target represents {profile['frozen_plan']['target']:,} terms.",
        rf"\textbf{{At the 20-second cutoff}}\quad Chudnovsky delivered {scores['PI-HYP-018']:,} correct decimal places and Campbell delivered {scores[CAMP_ID]:,}. "
        rf"Chudnovsky produced {scores['PI-HYP-018']/scores[CAMP_ID]:.2f} times as many verified digits on this machine.",
        r"\subsection*{Measurement records}",
        r"The project stores the three series' trial records in \path{performance/twenty_second_series/results/}. "
        r"Campbell's individual trials, four-way ranking and stage profile are in \path{performance/campbell_landen_profile/results/}. "
        r"The files \path{comparison.json} and \path{profile-comparison.json} in the latter directory contain the verified scores and the profile timings.",
        r"\hyperlink{ref-ranked}{Refined ranked formulas}\qquad\hyperlink{ref-trials}{Individual trials}\qquad\hyperlink{ten-catalogue}{Ten-second catalogue}"])


def master_text():
    rows, profile = load_results()
    ten = (DOC/"Pi_Atlas_Ten_Second_Atlas.tex").read_text(encoding="utf8")
    pre, body = ten.split(r"\begin{document}",1)
    pre = pre.replace("Pi Atlas | Ten-second computation of pi","Pi Atlas | Refined 20-second benchmark and 10-second catalogue")
    intro = [
        r"\fancyhead[R]{\small Refined 20-second benchmark}"
        r"\pdfbookmark[0]{Refined 20-second benchmark}{ref-study}"
        r"\hypertarget{ref-ranked}{}{\Large\color{teal}Pi Atlas}\hfill{\small 6 December 2026}\par\vspace{8pt}",
        r"{\Huge\bfseries Twenty seconds to compute \(\pi\)}\par",
        r"{\large Refined benchmark of four hypergeometric formulas on an AMD Ryzen 9 7950X}\par",
        r"\pdfbookmark[1]{Ranked formulas}{ref-ranking}\section*{Ranked formulas}",
        r"Rank is the best verified decimal prefix after the point across ten 20-second trials per formula. "
        r"Each formula reached its listed score in all ten trials. The 229-entry catalogue uses its own ten-second ranking, starting on page~\pageref{ten-study-page}.",
        r"{\small\hyperlink{ref-trials}{Measurement and trials}\qquad\hyperlink{ref-profile}{Matched-precision profile}"
        r"\qquad\hyperlink{ten-catalogue}{Ten-second catalogue}}\par",
        card(rows[0]),card(rows[1]),r"\clearpage\section*{Ranked formulas, continued}",card(rows[2]),card(rows[3]),
        trials_page(rows),profile_page(profile),
        r"\clearpage\fancyhead[R]{\small Ten-second computation of \(\pi\)}"
        r"\pdfbookmark[0]{Ten-second catalogue of 229 formulas}{ten-study-book}"
        r"\hypertarget{ten-catalogue}{}\phantomsection\label{ten-study-page}"]
    return pre+r"\begin{document}"+"\n\n"+"\n\n".join(intro)+"\n"+body


def build_master(stage, tex="tectonic"):
    stage = Path(stage).resolve()
    stage.mkdir(parents=True,exist_ok=True)
    (stage/(MASTER+".tex")).write_text(master_text(),encoding="utf8")
    shutil.copytree(DOC/"ten_second_figures",stage/"ten_second_figures",dirs_exist_ok=True)
    with (stage/"master-build.log").open("wb") as log:
        subprocess.run([tex,MASTER+".tex","--keep-logs"],cwd=stage,stdout=log,stderr=subprocess.STDOUT,check=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("stage",type=Path)
    parser.add_argument("--tex",default="tectonic")
    args = parser.parse_args()
    build_master(args.stage,args.tex)
