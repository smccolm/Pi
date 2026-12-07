"""Typeset a self-contained study of the ten-second experiment."""
from collections import Counter
from datetime import datetime,timedelta,timezone
import re
import statistics
from urllib.parse import quote

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from ten_study import HERE
import fast_engine as fast

DOC=HERE.parent/'docs'
FIG=DOC/'ten_second_figures'
RAW_SOURCE='Pi_Atlas_Ranked_LaTeX.txt'

FAMILIES={'ACC':'Tail corrections','ARC':'Arctangent and arcsine','BIN':'Binomial and factorial',
          'CLS':'Classical sums and products','CMP':'Nested constructions','DIG':'Digit-oriented series',
          'HYP':'Hypergeometric series','INT':'Integrals','ITR':'Iterations','PAR':'Parameterized series',
          'SAT':'Convolution series'}


def esc(value):
    chars={'&':r'\&','%':r'\%','#':r'\#','_':r'\_','$':r'\$','{':r'\{','}':r'\}',
           'π':r'\(\pi\)','λ':r'\(\lambda\)','√':r'\(\surd\)','ν':r'\(\nu\)','−':'-',
           '<':r'\(<\)','>':r'\(>\)','~':r'\textasciitilde{}','^':r'\textasciicircum{}'}
    return ''.join(chars.get(c,c) for c in str(value))


def number(n):
    if n is None:return '---'
    if n==int(n):return f'{int(n):,}'
    return f'{n:,.1f}'


def formula_link(ident):
    return rf'\hyperlink{{formula:{ident}}}{{{ident}}}'


def leading_equation(row):
    if row['id']=='PI-HYP-018':
        n=number(row['measured_steps']).replace(',','{,}')
        return (r'\formula{S_N=\sum_{n=0}^{N-1}\frac{(-1)^n(6n)!(13591409+545140134n)}'
                r'{(3n)!(n!)^3\,640320^{3n}},\qquad \pi_N=\frac{426880\sqrt{10005}}{S_N},'
                r'\quad N='+n+'}')
    return r'\formula{'+fast.ENTRIES[row['id']]['latex']+'}'


def catalogue_equation(entry):
    latex=entry['latex']
    if entry['id']=='PI-BIN-023':
        c,b,a=entry['params']['poly']
        polynomial=rf'\left({a} n^{{2}} + {b} n + {c}\right)'
        if polynomial not in latex:
            raise ValueError('The Sun polynomial no longer matches its catalogue expression')
        wrapped=(r'\left(\begin{gathered}'+rf'{a} n^{{2}}\\ {{}}+{b} n\\ {{}}+{c}'
                 +r'\end{gathered}\right)')
        display=latex.replace(polynomial,wrapped)
    elif entry['id']=='PI-DIG-006':
        terms=[rf'\frac{{{c}}}{{({a}n+{b})^{{{k}}}}}' for c,a,b,k in entry['params']['block']]
        if '+'.join(terms) not in latex:
            raise ValueError('The digit-series components no longer match their catalogue expression')
        groups=['+'.join(terms[i:i+3]) for i in range(0,len(terms),3)]
        display=latex.replace('+'.join(terms),r'\begin{gathered}'+r'\\ {}+'.join(groups)+r'\end{gathered}')
    else:
        return r'\formula{'+latex+'}'
    return '% Catalogue LaTeX: '+latex+'\n'+r'\formula{'+display+'}'


def raw_equation(latex):
    """Wrap the visible code between tokens while preserving its PDF copy text."""
    tokens=re.findall(r'\\(?:[A-Za-z]+|.)|[0-9]+|[A-Za-z]+|.',latex)
    lines=[]
    start=0
    remaining=len(latex)
    while start<len(tokens):
        nlines=(remaining+103)//104
        target=(remaining+nlines-1)//nlines
        end=start
        width=0
        candidates=[]
        while end<len(tokens) and width+len(tokens[end])<=104:
            width+=len(tokens[end])
            end+=1
            if end<len(tokens) and tokens[end-1]!=' ' and tokens[end]!=' ':
                if width>=remaining-(nlines-1)*104:
                    preferred=tokens[end] in (r'\\',r'\qquad',r'\quad','+','-','=')
                    cost=abs(target-width)-(10 if preferred else 0)
                    candidates.append((cost,end))
        if end==start:
            raise ValueError('LaTeX token exceeds the display width')
        if end<len(tokens) and candidates:
            end=min(candidates)[1]
        while tokens[end-1]==' ' or (end<len(tokens) and tokens[end]==' '):
            end-=1
        lines.append(''.join(tokens[start:end]))
        remaining-=len(lines[-1])
        start=end
    assert ''.join(lines)==latex
    marker=next(c for c in '|!@;:?' if c not in latex)
    # Emit a space glyph. A kerning-only gap can shift the PDF reader's
    # mapping between visible characters and ActualText in long numbers.
    code_lines=[r'{\ttfamily\char32}'.join(r'\verb'+marker+word+marker for word in line.split(' ')) for line in lines]
    code=(r'\\'+'\n').join(code_lines)
    copy_text='FEFF'+latex.encode('utf-16-be').hex()
    return (r'{\small\color{ink}\raggedright\noindent\leavevmode'
            +r'\special{pdf:code /Span << /ActualText <'+copy_text+r'> >> BDC}'
            +code+r'\special{pdf:code EMC}\par}')


def score_panel(row):
    trials=row['trials']
    mean=sum(t['correct_digits'] for t in trials)/sum(t['wall_seconds'] for t in trials)
    labels=['Correct digits in 10 s','Mean digits/s','Measured steps','Estimated steps']
    values=[number(row['best_digits']),f'{mean:,.2f}',number(row['measured_steps']),number(row['estimated_steps'])]
    return (r'\smallskip\begin{tabular*}{\linewidth}{@{}l@{\extracolsep{\fill}}rrr@{}}'
            +' & '.join(r'{\small '+label+'}' for label in labels)+r'\\'
            +' & '.join(r'\textbf{'+value+'}' for value in values)+r'\\\end{tabular*}\par')


def model_description(fit):
    if 'digits_per_step' in fit:
        return f"Geometric slope {fit['digits_per_step']:.5g} digits per step."
    if fit['type']=='power law':
        return f"Fitted error order {fit['order']:.4g}."
    if fit['type']=='iteration order':
        return f"Iteration order {fit['order']}."
    return f"Growing-depth offset {fit['offset']}."


def charts(rows):
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    top=rows[:15][::-1]
    fig,ax=plt.subplots(figsize=(8.2,5.0))
    for y,r in enumerate(top):
        points=[t['digits_per_second']/1e6 for t in r['trials']]
        ax.plot([min(points),max(points)],[y,y],color='#b0c6c9',lw=2)
        ax.scatter(points,[y]*len(points),s=15,color='#547d88',alpha=.55)
        ax.scatter([r['median_digits_per_second']/1e6],[y],s=38,marker='|',color='#663a22')
    ax.set_yticks(range(len(top)),[r['id'] for r in top])
    ax.set(xlabel='Million correct decimal digits per second',ylim=(-.7,len(top)-.3))
    ax.grid(axis='x',alpha=.2)
    fig.tight_layout()
    fig.savefig(FIG/'leaders.pdf',bbox_inches='tight')
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(8.4,3.8))
    for j,fam in enumerate(FAMILIES):
        group=[r for r in rows if r['family']==fam]
        points=[r['best_digits_per_second'] for r in group]
        ax.plot([j,j],[min(points),max(points)],color='#85aaa9',lw=2)
        ax.scatter([j]*len(group),points,s=12,color='#076c72',alpha=.5)
    ax.set_yscale('symlog',linthresh=1)
    ax.set(ylabel='Correct digits per second',xlabel='Catalogue family')
    ax.set_xticks(range(len(FAMILIES)),list(FAMILIES))
    ax.grid(axis='y',alpha=.19)
    fig.tight_layout()
    fig.savefig(FIG/'family_rates.pdf',bbox_inches='tight')
    plt.close(fig)


def table(cols,head,rows):
    data=[r'\begin{longtable}{@{}'+cols+r'@{}}',r'\toprule '+head+r'\\\midrule\endfirsthead',
          r'\toprule '+head+r'\\\midrule\endhead',r'\bottomrule\endfoot']
    data.extend(' & '.join(row)+r'\\' for row in rows)
    data.append(r'\end{longtable}')
    return '\n'.join(data)


PREAMBLE=r"""\documentclass[10pt,letterpaper]{article}
\usepackage[margin=.78in,headheight=16pt]{geometry}
\usepackage{fix-cm,amsmath,amssymb,graphicx,booktabs,longtable,array,xcolor,hyperref,needspace,fancyhdr}
\definecolor{ink}{HTML}{193646}\definecolor{teal}{HTML}{086F70}
\hypersetup{colorlinks=true,linkcolor=teal,urlcolor=teal,bookmarksdepth=2,pdfpagemode=UseNone,pdftitle={Pi Atlas | Ten-second computation of pi}}
\graphicspath{{ten_second_figures/}{Pi_Atlas/docs/ten_second_figures/}}
\pagestyle{fancy}\fancyhf{}\fancyhead[L]{\small\textcolor{teal}{PI ATLAS}}\fancyhead[R]{\small Ten-second computation of \(\pi\)}\fancyfoot[R]{\thepage}
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt}\setlength{\emergencystretch}{3em}
\setlength{\tabcolsep}{4pt}\renewcommand{\arraystretch}{1.15}\setcounter{tocdepth}{1}
\newsavebox{\formulaBox}
\newcommand{\formula}[1]{\par\sbox{\formulaBox}{$\displaystyle #1$}\begin{center}\ifdim\wd\formulaBox>\linewidth\resizebox{\linewidth}{!}{\usebox{\formulaBox}}\else\usebox{\formulaBox}\fi\end{center}}
\begin{document}
"""


def write_reports(rows,env,audit):
    charts(rows)
    experiments=len(rows)
    first=rows[0]
    leader_times=[t['last_report_ms'] for t in first['trials'] if t['last_report_ms'] is not None]
    gpu=env['gpu']
    all_trials=[t for r in rows for t in r['trials']]
    backends=Counter(r['backend'] for r in rows)
    cpu=[t['average_cpu_cores'] for t in all_trials]
    yukon=timezone(timedelta(hours=-7))
    local=lambda stamp:datetime.fromisoformat(stamp).astimezone(yukon).strftime('%d %b %Y, %H:%M')
    doc=[PREAMBLE,r'{\Large\color{teal}Pi Atlas}\par\vspace{8pt}',
         r'{\Huge\bfseries Ten seconds to compute \(\pi\)}\par',
         r'{\large Correct decimal digits, formula steps and throughput on a Windows desktop}\par\medskip',
         f"{experiments} catalogue entries across {len(FAMILIES)} families. Ten scored trials per entry, each in a fresh initialized process. "
         f"Measurements from {local(env['started_utc'])} to {local(audit['experiment_finished_utc'])}, Whitehorse time (UTC$-$7).",
         r'\section{Ranked formulas}',
         r'The score is the longest verified prefix after the decimal point in any of ten 10-second trials. '
         r'The measured step count comes from the checkpoint that produced that score. The estimate is the step count predicted for the same precision. '
         r'Mean digits/s divides the sum of all ten scores by 100 seconds. '
         r'Entries appear in descending score order. Equal scores share a score rank and are listed by descending median, then identifier.',
         r'{\small\hyperref[family-index]{Family index}\qquad\hyperref[measurement]{Measurement and verification}\qquad'
         r'\hyperref[score-index]{Score index}\qquad\hyperref[individual-trials]{Individual trial scores}}\par']
    analysis=[r'\clearpage\section{Benchmark summary}',
         r'\textbf{'+esc(first['name'])+' delivered '+number(first['best_digits'])+' consecutive correct decimal digits} '
         r'in a ten-second window, or '+number(first['best_digits_per_second'])+' digits per second. '
         f"Its median score was {number(first['median_digits'])} and its minimum was {number(first['minimum_digits'])}. "
         f"The winning publication represented {number(first['measured_steps'])} formula steps. "
         f"The selected implementation used {esc(first['implementation'])}. "
         f"Its final accepted reports arrived between {min(leader_times):,.1f} and {max(leader_times):,.1f} ms within their respective windows.",
         leading_equation(first),
         r'\small '+table(r'rl>{\raggedright\arraybackslash}p{2.0in}rrr',
             r'Rank & ID & Formula & Best digits & Median & Best digits/s',
             [[str(r['rank']),formula_link(r['id']),esc(r['name']),number(r['best_digits']),number(r['median_digits']),
               number(r['best_digits_per_second'])] for r in rows[:5]])+r'\normalsize',
         r'\begin{center}\includegraphics[width=.90\linewidth,height=3.00in,keepaspectratio]{leaders.pdf}\end{center}',
         r'\small Each dot represents one trial. The line spans the ten trials, and the vertical mark gives the median. Identical scores overlap.\normalsize',
         r'\clearpage\section{Measurement and verification}\label{measurement}',
         f"Each of the {number(audit['scored_trials'])} scored processes was allocated exactly 10,000 ms. "
         "The worker calculated a fresh finite approximation and sent complete values while refining it. "
         "An independent controller timestamped each complete message with the Windows performance counter. "
         "At the deadline a watchdog requested process termination. The score belongs to the last complete value received on time. "
         "The throughput denominator is always ten seconds, even when the worker was still calculating its next update at termination.",
         f"{audit['zero_publication_trials']} scored windows ended without a complete publication. "
         f"The receiver discarded {number(audit['rejected_late_messages'])} late messages. "
         f"Median and maximum watchdog dispatch delays were {audit['kill_jitter_ms_median']:.3f} and {audit['kill_jitter_ms_max']:.3f} ms respectively. "
         "The acceptance boundary was enforced independently of this operating-system latency.",
         f"The study retained {audit['pilot_windows']:,} completed calibration windows. "
         f"{len(audit['failed_pilots'])} pilot configurations reported an error. "
         "Calibration selected the configuration with the largest verified decimal prefix for each entry. "
         "Only the numerical settings were passed to each of the ten scored processes. "
         "Library loading and GPU compilation preceded the clock. Coefficient construction, arithmetic, synchronization, transfers and materializing a complete number consumed the time budget.",
         "After timing, the controller decoded the exact binary mantissa and exponent. "
         r"The verifier certified the decimal prefix of a reference interval for \(\pi\) with Arb and independently checked it with MPFR. "
         "The audit recomputed the decimal truncation at the first mismatching digit from each distinct binary certificate. "
         f"It checked {number(audit['unique_certificates'])} distinct outputs, the chronological checkpoint ledger, all process exits and the absence of overlapping trial windows.",
         f"Entries are ranked by their best score across ten trials. Equal scores share a rank. The median is the mean of the fifth and sixth ordered scores. "
         "The minimum and the per-trial table show run-to-run variation. These are measured results for this implementation and host.",
         r'\subsection*{Hardware and arithmetic}',
         esc(f"{env['cpu']}, {env['physical_cores']} physical cores, {env['available_logical_cpus']} logical processors, {env['ram_bytes']/2**30:.1f} GiB usable RAM. "
             f"{env['platform']}. {gpu['name']}, {gpu['vram_bytes']/2**30:.1f} GiB device memory. "
             f"CPython {env['python']}, FLINT {env['flint']}, GMP {env['gmp']}, MPFR {env['mpfr']}, "
             f"CuPy {gpu['cupy']} and CUDA runtime {gpu['runtime']//1000}.{gpu['runtime']%1000//10}."),
         "CPU use is total process CPU seconds divided by ten. A value of four means the process consumed the equivalent of four cores for the window. "
         f"Across scored trials the median was {statistics.median(cpu):.2f} cores and the observed maximum was {max(cpu):.2f}. "
         f"The selected configurations used native CPU arithmetic for {backends['native']} entries, compiled CPU loops for {backends['compiled']}, and CUDA for {backends['cuda']}. "
         "GPU execution is outside the CPU counter. Background activity and publication timing can affect an individual result.",
         r'\clearpage\section{Interpreting formula steps}',
         r'\(N\) is the truncation index or completed update count carried by the scored publication. '
         "The tables also give an independent estimate of how much mathematical work is usually needed for that prefix length. "
         "The measured count is a witness that those steps produced the score. Establishing the earliest possible matching step would require examining the preceding approximations.",
         r'For geometric convergence the model uses \(D(N)\simeq D_0+a(N-N_0)\), where \(D=-\log_{10}|x_N-\pi|\). '
         "It uses the catalogue slope when known and anchors the intercept to a finite evaluation. "
         "When a geometric slope is unavailable it fits the slope at two finite truncations. "
         r'For power-law errors it fits \(D(N)\simeq D_0+p\log_{10}(N/N_0)\) using finite evaluations at 128 and 512 steps. '
         r'For order-\(q\) iterations it uses \(D(N)\simeq D_0q^{N-N_0}\). '
         r'For the growing-depth construction it inverts \(D(N)\simeq\log_{10}(4)N(N+c)\).',
         "The model substitutes the observed prefix length for absolute decimal accuracy and rounds the inferred count upwards. "
         "Decimal carries, alternating errors, precision limits and overshooting a target can separate this estimate from the measured count. "
         "Sampling a quadrature rule at many points in binary64 can exhaust the available significant digits. The CSV files identify the fit and record both counts.",
         "A Machin step adds a term to every angle. A Simpson panel covers two subintervals. Nested constructions include the radical depth and the terms in each inner sum. "
         "Each formula record gives its step convention and the work at its winning checkpoint.",
         r'\begin{center}\includegraphics[width=.91\linewidth]{family_rates.pdf}\end{center}',
         "One point represents the best ten-second rate of one catalogue entry. Each vertical segment spans a mathematical family.",
         r'\clearpage\section{Score index}\label{score-index}',
         "Select a formula ID to open its equation and measured result. Best, median and minimum count consecutive correct decimal digits following the decimal point. The final columns give the measured and inferred step counts for the best score.",
         r'\small '+table('rlrrrrr',r'Rank & Formula ID & Best & Median & Minimum & Measured \(N\) & Estimated \(N\)',
                         [[str(r['rank']),formula_link(r['id']),number(r['best_digits']),number(r['median_digits']),number(r['minimum_digits']),
                           number(r['measured_steps']),number(r['estimated_steps'])] for r in rows])+r'\normalsize']
    appendix=[r'\clearpage\section{Individual trial scores}\label{individual-trials}',
         "Each formula occupies two rows. Trials 1 through 5 appear on the first row and trials 6 through 10 on the next. Every value is a verified correct-digit count at ten seconds."]
    trial_rows=[]
    for r in rows:
        for k in (0,5):
            trial_rows.append([formula_link(r['id']),'1--5' if k==0 else '6--10']+
                              [number(t['correct_digits']) for t in r['trials'][k:k+5]])
    appendix.append(r'\small '+table('llrrrrr','Formula ID & Trials & 1 / 6 & 2 / 7 & 3 / 8 & 4 / 9 & 5 / 10',trial_rows)+r'\normalsize')
    appendix+= [r'\clearpage\section{Implementation and publication}',
           "Workers is the configured CPU worker count. Cores gives the median observed CPU use. Last ms and reports describe the winning trial."]
    appendix.append(r'\small '+table(r'l>{\raggedright\arraybackslash}p{2.65in}rrrr','ID & Implementation & Workers & Cores & Last ms & Reports',
             [[formula_link(r['id']),esc(r['implementation']),number(r['workers']),f"{r['median_cpu_cores']:.2f}",
               number(r['winning_last_report_ms']),str(r['winning_checkpoints'])] for r in rows])+r'\normalsize')
    catalogue=[]
    compact=[]
    raw_records=[]
    rank_counts=Counter(r['rank'] for r in rows)
    for position,r in enumerate(rows,1):
        ident=r['id']
        e=fast.ENTRIES[ident]
        raw_records.extend([f"{position}. {ident} {e['name']}",e['latex'],''])
        heading=(r'\noindent\begin{minipage}{\linewidth}\smallskip'
                 +rf"\pdfbookmark[2]{{{position}. {ident} {esc(e['name'])}}}{{ranked-{ident}}}"
                 +rf'\hypertarget{{formula:{ident}}}{{}}'
                 +r'{\large\bfseries\color{ink}'+f'{position}. '+ident+r'\quad '+esc(e['name'])+r'}\par')
        if rank_counts[r['rank']]>1:
            heading+=r'{\small\itshape Tied score rank '+str(r['rank'])+r'}\par'
        inner=' '+esc(r['inner_work'])+'.' if r['inner_work']!=e['step'] else ''
        body=[heading,catalogue_equation(e),r'{\small\bfseries Raw LaTeX}\par',raw_equation(e['latex']),
              score_panel(r),
              r'\smallskip\textbf{Scoring trial} '+str(r['winning_trial'])+' of 10, '
              +number(r['best_digits_per_second'])+r' digits/s.\par',
              r'\textbf{Step definition}\quad '+esc(e['step'])+'.'+inner+r'\par',
              r'\textbf{Algorithm}\quad '+esc(r['implementation'])+r'.\par']
        sources=', '.join(r'\hyperref[src:'+s+']{'+s+'}' for s in e['sources'])
        evidence=r'{\small\textbf{Sources}\quad '+sources+'. '+esc(e['locator'])+'. '+esc(e['status'])+r'.\par}'
        end=r'\vspace{6pt}{\color{teal}\hrule}\vspace{4pt}\end{minipage}\par'
        compact.extend([*body,evidence,end])
        conv=e['convergence']
        if e['kind']=='saha':
            convergence='The convergence rate depends on the parameter.'
        elif conv.startswith(r'\text{') and conv.endswith('}') and conv.count('{')==1:
            convergence=esc(conv[6:-1])+'.'
        else:
            convergence=r'\('+conv+r'\).'
        pts=', '.join(number(p['matching_digits'])+('+' if p['precision_capped'] else '') for p in r['profile'] if p['steps'] in (1,2,4,8))
        samples=r'\textbf{Finite samples}\quad '+pts+r' correct digits at \(N=1,2,4,8\).'
        if '+' in pts:
            samples+=' A plus sign marks a precision limit.'
        catalogue.extend([*body,r'\textbf{Convergence}\quad '+convergence+' '+model_description(r['model'])+r'\par',
                          samples+r'\par',evidence,end])
    (DOC/RAW_SOURCE).write_text('\n'.join(raw_records),encoding='utf8')
    families=[]
    for fam,title in FAMILIES.items():
        members=[r for r in rows if r['family']==fam]
        leader=members[0]
        families.append([fam,title,str(len(members)),str(leader['rank']),formula_link(leader['id'])])
    index=[r'\clearpage\section{Family index}\label{family-index}',
           table('llrrl','ID family & Formula family & Entries & Best score rank & Leading formula',families),
           r'In the hypergeometric equations, \((a)_0=1\) and \((a)_n=\prod_{j=0}^{n-1}(a+j)\). '
           r'For entries that use \(N\) Taylor terms per angle, '
           r'\(\arctan_N(x)=\sum_{j=0}^{N-1}(-1)^j x^{2j+1}/(2j+1)\).']
    register=[r'\clearpage\section{Source register}']
    for key,s in fast.CAT['sources'].items():
        url=quote(s['url'],safe=':/?&=+#@;.~,%').replace('%',r'\%').replace('#',r'\#')
        link=r' \href{'+url+r'}{Open source.}' if url else ''
        register.append(r'\needspace{4\baselineskip}\textbf{'+key+r'}\phantomsection\label{src:'+key+r'}\quad '+esc(s['title'])+'. '+esc(s['note'])+link+r'\par')
    for filename,entries in [('Pi_Atlas_Ten_Second_Report.tex',compact),('Pi_Atlas_Ten_Second_Atlas.tex',catalogue)]:
        (DOC/filename).write_text('\n\n'.join(doc+entries+index+analysis+appendix+register)+'\n\\end{document}\n',encoding='utf8')

