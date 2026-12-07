"""Publish rankings, trial exports, figures, and the Windows LaTeX chapter."""
import csv
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT/'performance'
OUT = HERE/'cutoff_results'
DOC = ROOT/'docs'
FIG = DOC/'figures'
COLORS = {'ACC':'#9b653c','ARC':'#497c9c','BIN':'#425f85','CLS':'#898c4d','CMP':'#576f3c',
          'DIG':'#8f5d96','HYP':'#087c75','INT':'#a3614f','ITR':'#8963ac','PAR':'#82705b','SAT':'#4d8d9a'}

def read(path):
    return json.loads(path.read_bytes())

def tex(value):
    special={'&':r'\&','%':r'\%','#':r'\#','_':r'\_','$':r'\$','√61':r'\(\sqrt{61}\)','π':r'\(\pi\)'}
    value=str(value)
    for key,replacement in special.items():
        value=value.replace(key,replacement)
    return value

def plot_results(rows):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.labelcolor':'#173444','text.color':'#173444'})
    def save(fig, name):
        fig.tight_layout()
        for fmt in ('pdf','png'):
            fig.savefig(FIG/(name+'.'+fmt),bbox_inches='tight',dpi=160)
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(8.7,5.7))
    top=rows[:20][::-1]
    ax.barh([r['id'] for r in top],[r['maximum_digits'] for r in top],color=[COLORS[r['family']] for r in top])
    ax.ticklabel_format(style='plain',axis='x')
    ax.set(xlabel='Most verified digits at the one-second cutoff',title='Twenty highest scores on the Windows PC')
    ax.grid(axis='x',alpha=.18);save(fig,'one_second_leaders')
    fig,ax=plt.subplots(figsize=(8.3,3.9))
    for family in sorted(COLORS):
        rr=[r for r in rows if r['family']==family]
        ax.scatter([r['median_cpu_cores'] for r in rr],[r['maximum_digits']+1 for r in rr],
                   s=18,alpha=.72,color=COLORS[family],label=family)
    ax.set(yscale='log',xlabel='Observed process CPU seconds per wall second',ylabel='Best cutoff digits + 1 (log scale)')
    ax.legend(ncol=6,fontsize=8);ax.grid(alpha=.18);save(fig,'one_second_cpu')
    fig,ax=plt.subplots(figsize=(8.3,3.6))
    for family in sorted(COLORS):
        digits=[r['maximum_digits']+1 for r in rows if r['family']==family]
        ax.plot([family,family],[min(digits),max(digits)],color=COLORS[family],lw=2)
        ax.scatter([family],[statistics.median(digits)],color=COLORS[family])
    ax.set(ylabel='Best cutoff digits + 1 (log scale)',yscale='log',xlabel='Catalogue family')
    ax.grid(axis='y',alpha=.18);save(fig,'one_second_families')

def export_csv(path, rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)

def params_for(entry, n):
    p=entry['params'];k=entry['kind']
    if k=='growing':return f"Offset {p['offset']}. This trial evaluates {n+p['offset']:,} radical updates and {n:,} terms in each of two sums."
    if k=='nested':return f"Depth {p['depth']}. This trial evaluates {p['depth']-1:,} radical updates and {n:,} terms in each of two sums."
    if k in ('halfangle','halfangle_asin'):return f"Depth {p['depth']}. This trial evaluates {p['depth']:,} radical updates before its {n:,}-term series."
    if k=='madhava_correction':return f"Correction order {p['order']}."
    if k=='saha':return f"Parameter λ = {p['lambda']}."
    if k in ('agm','cubic','quartic','nonic'):return 'The iteration step is one update of the recurrence. Batch kernels may terminate at their working precision.'
    return ''

MODES={'stream':'Incremental blocks or recurrence updates','batch':'Growing native evaluations, small first checkpoint','staged':'Growing native evaluations, intermediate first checkpoint'}

def report_ms(t):
    return t['last_report_ns']/1e6 if t['last_report_ns'] is not None else None

def quantile(values, q):
    a=sorted(values);k=(len(a)-1)*q;i=int(k)
    return a[i]+(a[min(i+1,len(a)-1)]-a[i])*(k-i)

def build():
    data=read(OUT/'all_results.json');env=data['environment'];audit=read(OUT/'audit.json')
    host=read(HERE/'local_results/windows_host.json');gpu=env['gpu']
    env.setdefault('throughput_calibration_timing',env['timing'])
    env['timing']=env['protocol'];env['windows_preflight']=host
    (OUT/'environment.json').write_text(json.dumps(env,indent=2),encoding='utf8')
    (OUT/'all_results.json').write_text(json.dumps(data,indent=2),encoding='utf8')
    entries={e['id']:e for e in read(ROOT/'catalogue.json')['entries']}
    rows=sorted(data['rows'],key=lambda r:(-r['maximum_digits'],-r['median_digits'],r['id']))
    assert len(rows)==len(entries)==audit['entries'] and audit['verified_trials']==3*len(rows)
    profiles=defaultdict(list)
    for p in read(ROOT/'results/all_profiles.json')['rows']:
        profiles[p['id']].append({k:p[k] for k in ('steps','matching_digits','precision_capped')})
    ranked=[];trials=[];browser=[]
    for i,r in enumerate(rows):
        key=r['id'];e=entries[key];selected=r['selected'];runs=r['runs']
        best=max(runs,key=lambda t:t['matching_digits'])
        n=best.get('steps',0);d=best.get('working_dps',0)
        rank=i+1 if i==0 or r['maximum_digits']!=rows[i-1]['maximum_digits'] else ranked[-1]['rank']
        item=dict(rank=rank,id=key,name=r['name'],family=r['family'],maximum_digits=r['maximum_digits'],
                  median_digits=r['median_digits'],minimum_digits=r['minimum_digits'],budget_seconds=1,
                  median_cpu_cores=r['median_cpu_cores'],backend=selected['backend'],implementation=selected['implementation'],
                  strategy=r['strategy'],workers=selected['workers'],best_trial=runs.index(best)+1,
                  steps=n,working_dps=d,best_last_report_ms=report_ms(best),best_checkpoint_count=best['checkpoint_count'])
        ranked.append(item)
        shown=[]
        for j,t in enumerate(runs,1):
            tr=dict(id=key,trial=j,budget_seconds=t['budget_ns']/1e9,matching_digits=t['matching_digits'],status=t['status'],
                    last_report_ms=report_ms(t),checkpoint_count=t['checkpoint_count'],steps=t.get('steps'),working_dps=t.get('working_dps'),
                    backend=t['backend'],implementation=t['implementation'],strategy=t['strategy'],workers=t['workers'],
                    process_cpu_seconds=t['cpu_seconds'],average_cpu_cores=t['average_cpu_cores'],
                    kill_requested_ms=t['kill_requested_ns']/1e6,joined_ms=t['joined_ns']/1e6,
                    rejected_late_messages=t['rejected_late_messages'],verification_seconds=t.get('verification_seconds'),
                    verification_ceiling=t.get('verification_ceiling'))
            trials.append(tr);shown.append(tr)
        browser.append(dict(item,step=e['step'],parameter_note=params_for(e,n),strategy_label=MODES[r['strategy']],
                            profile=sorted(profiles[key],key=lambda p:p['steps']),trials=shown))
    export_csv(OUT/'One_Second_Results.csv',ranked);export_csv(OUT/'One_Second_Trials.csv',trials)
    (OUT/'browser_results.json').write_text(json.dumps(dict(environment=env,rows=browser)),encoding='utf8')
    plot_results(rows)
    leader=ranked[0];runs=[t for r in rows for t in r['runs']]
    received=[report_ms(t) for t in runs if t['last_report_ns'] is not None]
    jitter=[(t['kill_requested_ns']-10**9)/1e6 for t in runs]
    cps=[t['checkpoint_count'] for t in runs]
    gpubest=[r for r in rows if r['selected']['backend']=='cuda']
    tested=[r for r in rows if any(p.get('run',{}).get('backend')=='cuda' for p in r['pilots'])]
    unsuccessful=[(r['id'],p.get('error','no checkpoint')) for r in rows for p in r['pilots'] if p.get('run',{}).get('status')!='published']
    initial_scores=[t['matching_digits'] for t in rows[0]['runs']]
    title=(r'\textcolor{teal}{\bfseries Windows one-second winner}\par '
           +tex(leader['name'])+' ('+leader['id']+') published '
           +f"\\textbf{{{leader['maximum_digits']:,} correct decimal digits}} by the hard cutoff. "
           +r'The full desktop study begins on page~\pageref{pc-study}.')
    (DOC/'windows_highlight.tex').write_text(title+'\n',encoding='utf8')
    body=[]
    def put(t):body.append(t+'\n')
    put(r'\clearpage\section{One second on the Windows desktop}\label{pc-study}')
    put(f"\\textbf{{{tex(leader['name'])} won with {leader['maximum_digits']:,} consecutive correct decimal digits.}} "
        f"Its three one-second scores were {', '.join(f'{x:,}' for x in initial_scores)}. "
        f"The controller stopped each of the {len(runs)} scored workers at its own one-second cutoff. "
        "The value scored was the last complete approximation the controller had received at the cutoff.")
    put(r'\subsection*{Highest observed scores}')
    body.append(r'\begingroup\small\setlength{\tabcolsep}{3pt}\begin{tabular}{@{}rl>{\raggedright\arraybackslash}p{1.95in}rrr@{}}\toprule Rank & Identifier & Formula & Best digits & Median digits & Last ms\\\midrule')
    for r in ranked[:5]:
        body.append(f"{r['rank']} & {r['id']} & {tex(r['name'])} & {r['maximum_digits']:,} & {r['median_digits']:,} & {r['best_last_report_ms']:.3f}"+r'\\')
    body.append(r'\bottomrule\end{tabular}\endgroup\par\medskip')
    put('Best digits is the largest of three final scores. Equal best scores share a rank. Median digits and the individual trials show how reproducibly each implementation delivered that prefix. Report time locates the last accepted message within the full 1,000 ms window.')
    put(r'\begin{figure}[htbp]\centering\includegraphics[width=.91\linewidth]{figures/one_second_leaders.pdf}\caption{Top twenty implementations by the best of three hard-cutoff scores.}\end{figure}')
    put(r'\clearpage\subsection*{The stopwatch and the last report}')
    put(r'An initialized child process evaluated one catalogue entry and repeatedly sent complete approximations to an independent controller. Each message carried the exact binary mantissa and exponent of the candidate, its step count and its working precision. Numerical setup, arithmetic, serialization and transfer all consumed time in the one-second window.')
    put(r'The worker and controller shared the Windows performance-counter clock. The interval was exactly \(10^9\) nanoseconds. The controller stamped a message after receiving its entire payload. At the deadline a watchdog requested process termination, including when a native kernel was still executing. The last completely received message with a timestamp at or before the deadline won the trial. A missing publication scores zero. No partial message or late result enters the ranking.')
    put(f"Every ranked trial had the same 1,000 ms budget. The final accepted publication arrived at a median {statistics.median(received):.3f} ms "
        f"(range {min(received):.3f}--{max(received):.3f} ms). The median worker published {statistics.median(cps):g} complete approximations "
        f"(range {min(cps)}--{max(cps)}). The remaining time went to the next refinement and communication. "
        f"{sum(t['checkpoint_count']==0 for t in runs)} trials had no complete publication.")
    spread=max(rows,key=lambda r:r['maximum_digits']-r['minimum_digits'])
    low=min(spread['runs'],key=lambda t:t['matching_digits']);high=max(spread['runs'],key=lambda t:t['matching_digits'])
    if low['matching_digits']<high['matching_digits'] and low['last_report_ns'] is not None:
        put(f"{spread['id']} had the widest score range. In one trial its last complete report arrived at {report_ms(low):.3f} ms, "
            f"with {low['matching_digits']:,} correct digits. In another it delivered {high['matching_digits']:,} digits at {report_ms(high):.3f} ms. "
            "These scores retain the output available when each worker was stopped.")
    put(f"Windows scheduling caused a median {statistics.median(jitter):.3f} ms delay between the logical cutoff and the watchdog's termination request "
        f"(95th percentile {quantile(jitter,.95):.3f} ms, maximum {max(jitter):.3f} ms). "
        f"The controller rejected {sum(t['rejected_late_messages'] for t in runs)} complete late messages across scored trials. "
        "The raw files retain the requested stop time and the time the parent finished joining the worker. Process CPU seconds divided by the one-second budget measures worker CPU use, including the small termination overhead. GPU activity is outside Windows process CPU time.")
    put(r'\subsection*{Machine and calibration}')
    put(f"{tex(host['os_edition'])}, {tex(env['platform'])}. {tex(env['cpu'])}, {env['physical_cores']} physical cores, "
        f"{env['available_logical_cpus']} logical processors. Installed RAM was {sum(host['memory_module_bytes'])/2**30:.0f} GiB, "
        f"with {env['ram_bytes']/2**30:.2f} GiB usable and {host['available_bytes_at_preflight']/2**30:.2f} GiB available at preflight. "
        f"The {tex(gpu['name'])} exposed {gpu['vram_bytes']/2**30:.2f} GiB of device memory and {gpu['multiprocessors']} multiprocessors. "
        f"NVIDIA driver {tex(host['nvidia_driver'])}, CUDA runtime {gpu['runtime']//1000}.{gpu['runtime']%1000//10}, "
        f"toolkit {tex(host['cuda_compiler'].split(', ')[-1])}, CuPy {gpu['cupy']}.")
    put(f"Scored runtime was 64-bit CPython {env['python']} with FLINT {env['flint']}, python-flint {env['python_flint']}, "
        f"{env['gmp']}, {env['mpfr']}, gmpy2 {env['gmpy2']}, NumPy {env['numpy']} and Numba {env['numba']}. "
        f"{tex(host['other_python'])} was also present. The cutoff study started at {tex(env['started_utc'][:19].replace('T',' '))} UTC. "
        "The PC remained an ordinary interactive Windows system. Background activity can affect a close ranking.")
    put(r'An earlier local calibration measured throughput for the formula-specific kernels at different workloads and eligible CPU thread counts, including 1, 16 and 32. Its workload sizes and backend choices supplied starting points. The cutoff study then ran independent one-second pilots for the publication schedules and applicable backends. The pilot with the most correct final digits selected the configuration, breaking ties by the number of reports. Three new workers ran the scored trials. Only numerical settings carried forward. Every worker computed its own formula values from scratch.')
    put(f"Initialization included loading native libraries, testing the FLINT bridge, and warming applicable Numba or CUDA kernels before the start signal. "
        f"The hard-cutoff experiment recorded {audit['scored_and_pilot_windows']-len(runs)} complete pilot windows. "
        f"{len(unsuccessful)} pilot configurations failed or produced no report. Every scored and retained pilot interval was checked for overlap.")
    if unsuccessful:
        put('The raw per-formula pilot logs identify the excluded configurations for '+', '.join(sorted({k for k,_ in unsuccessful}))+'.')
    put(r'\subsection*{How formulas publish refinements}')
    put(r'Hypergeometric streams sum consecutive finite blocks and retain the accumulated prefix. The starting coefficient of a new block comes from its exact binomial factors. Two contiguous sums recover the constant and index-weighted terms. Rational-parameter polynomial plans can shift the polynomial variable by the completed step count. Rational-block and arctangent streams retain their prefix and shift the lower summation index. Corrected Leibniz streams apply the prescribed tail correction after each block. Iterative streams carry their recurrence state, and eligible GPU summations accumulate disjoint ranges.')
    put(r'Alternative schedules use increasingly large native finite evaluations, each of which publishes a complete approximation. These schedules suit kernels whose internal binary-splitting tree or quadrature does not expose a partial output. The implementation immediately starts its next evaluation after publishing. The earlier local batch times remain calibration data. The Windows ranking exclusively uses messages from hard-stopped workers.')
    put(f"{sum(r['strategy']=='stream' for r in rows)} of {len(rows)} entries selected incremental computation. "
        f"{sum(r['selected']['workers']>1 for r in rows)} selected more than one requested CPU worker. "
        f"The largest observed median CPU use was {max(r['median_cpu_cores'] for r in rows):.2f} cores. "
        "The chosen schedule and implementation for every entry appear in the configuration table. Different checkpoint sizes, kernels or CPU allocations could change the rankings.")
    put(r'All radical preparation and inner sums belong to the measured work. For example, PI-CMP-002 performs \(N+1658\) radical updates and \(N\) terms in each of two sums at its default offset. Its step profile shows matched digits by \(N\), while its final publication age reflects the cost of completing the entire nested calculation.')
    put(r'For the level-7 convolution, PI-SAT-001 obtains exact coefficients from \(s_0=1,s_1=4\) and \((n+1)^3s_{n+1}=(2n+1)(13n^2+13n+4)s_n+3n(9n^2-1)s_{n-1}\). The recurrence and its binomial sum appear in Michael D. Hirschhorn, \href{https://web.maths.unsw.edu.au/~mikeh/webpapers/paper182.pdf}{\emph{A Sequence Considered by Shaun Cooper}}, p.~1.')
    put(r'\subsection*{GPU and CPU results}')
    put(f"The RTX 4090 entered one-second pilots for {len(tested)} entries and won configuration selection for {len(gpubest)}. "
        f"Its CUDA kernels used compensated binary64 arithmetic, {gpu['blocks']} blocks of 256 threads, and host reduction. "
        "Device synchronization and transfer preceded publication. CPU multiprecision kernels could continue beyond binary64 accuracy.")
    body.append(r'\begin{tabular}{@{}lrrl@{}}\toprule Identifier & GPU pilot digits & Best CPU pilot digits & Selected backend\\\midrule')
    for r in sorted(tested,key=lambda v:v['id']):
        pilots=[p['run'] for p in r['pilots'] if 'run' in p]
        cpu=max((t['matching_digits'] for t in pilots if t['backend']!='cuda'),default=0)
        device=max(t['matching_digits'] for t in pilots if t['backend']=='cuda')
        body.append(f"{r['id']} & {device:,} & {cpu:,} & {tex(r['selected']['backend'])}"+r'\\')
    body.append(r'\bottomrule\end{tabular}\par\medskip')
    put(r'\begin{figure}[htbp]\centering\includegraphics[width=.86\linewidth]{figures/one_second_cpu.pdf}\caption{Observed worker CPU time per one-second window and best cutoff score.}\end{figure}')
    put(r'\begin{figure}[htbp]\centering\includegraphics[width=.86\linewidth]{figures/one_second_families.pdf}\caption{Range of best cutoff scores within each mathematical family. Points show family medians.}\end{figure}')
    put(r'\subsection*{Accuracy and reproduction}')
    put(f"All {len(rows)} original optimized implementations passed finite checks on Windows. An additional {audit['stream_pairs_checked']} formula/backend streaming pairs "
        "were checked against direct finite evaluations. CUDA passed ten CPU agreement checks and a disjoint-range kernel check. After each clock stopped, Arb enclosed pi and an independent MPFR value cross-checked the decimal scale. The verifier extended precision until it found the first mismatch against the exact reported dyadic number. A separate audit replayed each deadline ledger and checked the decimal floors at the claimed prefix and the following digit.")
    diag=next(r for r in rows if r['id']=='PI-HYP-026')
    put(f"PI-HYP-026 delivered {diag['maximum_digits']:,} correct digits in its best cutoff trial (median {diag['median_digits']:,}). "
        +"At "+', '.join(str(v['steps']) for v in audit['pi_hyp_026_finite_checks'])+" terms the direct and optimized versions agreed, giving "
        +', '.join(str(v['matching_digits']) for v in audit['pi_hyp_026_finite_checks'])+" correct digits. The supplied files contain no raw one-second certificate for the old cloud zero, so its cause remains unresolved.")
    put(r'The catalogue gives the mathematical source and step convention for each ID. A finite-output check certifies the measured prefix. The batch kernels guard allocations at ten million nominal decimal digits. The teaching profiles use a separate precision limit. Study scope is the catalogue and implementations supplied for this PC. The historical Xeon digit-target experiments retain their own provenance elsewhere in the main report.')
    put(r'From the project directory, the following commands reproduce the cutoff sweep using the supplied local workload calibration. They validate the implementations, run timed workers and audit their outputs. A fresh output directory preserves the published run. Per-entry JSON files include exact output numbers and every accepted publication timestamp. The two CSV files contain the rankings and the three individual runs.')
    body.append(r'\begin{verbatim}'+'\npython -X utf8 performance/check_implementations.py\npython -X utf8 performance/validate_streams.py\npython -X utf8 performance/cutoff.py --output performance/repeat_cutoff\npython -X utf8 performance/audit_results.py performance/repeat_cutoff\n'+r'\end{verbatim}')
    put(r'For this edition \path{performance/build_report.py} publishes from \path{performance/cutoff_results/}. Compile the main and companion LaTeX sources in \path{docs/} with Tectonic.')
    (DOC/'windows_study.tex').write_text('\n'.join(body),encoding='utf8')
    tables=[r'\clearpage\section{Windows rankings and individual trials}\label{pc-trials}',
            'The best trial determines rank. The minimum and median are shown alongside the best score. All three workers for each entry received exactly one second.',
            r'\begingroup\small\setlength{\tabcolsep}{4pt}\begin{longtable}{@{}rl>{\raggedright\arraybackslash}p{1.72in}rrr@{}}\toprule Rank & Identifier & Formula & Best digits & Median & Minimum\\\midrule\endhead']
    for r in ranked:
        tables.append(f"{r['rank']} & {r['id']} & {tex(r['name'])} & {r['maximum_digits']:,} & {r['median_digits']:,} & {r['minimum_digits']:,}"+r'\\')
    tables.extend([r'\bottomrule\end{longtable}\endgroup',r'\clearpage\subsection*{Three raw trials per entry}',
                   'Each pair gives the last complete message arrival in milliseconds after start, followed by its verified fractional digits. The cutoff was 1,000 ms in every column.',
                   r'\begingroup\small\setlength{\tabcolsep}{4pt}\begin{longtable}{@{}lrrrrrr@{}}\toprule &\multicolumn{2}{c}{Trial 1}&\multicolumn{2}{c}{Trial 2}&\multicolumn{2}{c}{Trial 3}\\ Identifier & Last ms & Digits & Last ms & Digits & Last ms & Digits\\\midrule\endhead'])
    for r in sorted(rows,key=lambda v:v['id']):
        values=[r['id']]
        for t in r['runs']:
            values.extend([f"{report_ms(t):.3f}" if t['last_report_ns'] is not None else '--',f"{t['matching_digits']:,}"])
        tables.append(' & '.join(values)+r'\\')
    tables.extend([r'\bottomrule\end{longtable}\endgroup',r'\clearpage\subsection*{Configuration and observed work}',
                   'Steps gives the step count or recurrence bound in the highest-scoring final message. Workers is the requested CPU count. Cores is median observed process CPU seconds per one-second trial. Reports counts all complete publications in the best trial. The CSV gives the precision and schedule for every trial.',
                   r'\begingroup\small\setlength{\tabcolsep}{3pt}\begin{longtable}{@{}l>{\raggedright\arraybackslash}p{1.94in}rrrr@{}}\toprule Identifier & Implementation & Steps & Workers & Cores & Reports\\\midrule\endhead'])
    for r in sorted(ranked,key=lambda v:v['id']):
        label=r['implementation']+(' (incremental)' if r['strategy']=='stream' else ' (growing evaluations)')
        tables.append(f"{r['id']} & {tex(label)} & {r['steps']:,} & {r['workers']} & {r['median_cpu_cores']:.2f} & {r['best_checkpoint_count']}"+r'\\')
    tables.append(r'\bottomrule\end{longtable}\endgroup')
    (DOC/'windows_trials.tex').write_text('\n'.join(tables),encoding='utf8')
    pre=(DOC/'Pi_Atlas_Report.tex').read_text(encoding='utf8').split(r'\begin{document}',1)[0]
    cover=r'''\begin{document}\thispagestyle{empty}
{\color{teal}\large PI ATLAS / WINDOWS PERFORMANCE STUDY}\par\vspace{22pt}
{\color{ink}\fontsize{34}{39}\selectfont The one-second cutoff}\par\vspace{12pt}
\input{windows_highlight}\par\vspace{12pt}
\tableofcontents\input{windows_study}\input{windows_trials}\end{document}
'''
    (DOC/'Pi_Atlas_One_Second_Report.tex').write_text(pre+cover,encoding='utf8')
    print('Published',len(ranked),'rankings and',len(trials),'hard-cutoff trials.')

if __name__=='__main__':build()

