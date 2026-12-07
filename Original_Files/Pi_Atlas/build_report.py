"""Build standardized LaTeX documentation, data tables and publication charts.
Requires Matplotlib for authoring. The runnable application does not need it.
Compile with: tectonic docs/Pi_Atlas_Report.tex
"""
import csv,json,math,re
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

ROOT=Path(__file__).resolve().parent
DOC=ROOT/'docs';FIG=DOC/'figures';FIG.mkdir(parents=True,exist_ok=True)
DATA=json.loads((ROOT/'catalogue.json').read_text())
ENTRIES=DATA['entries'];BYID={e['id']:e for e in ENTRIES}
load=lambda name:json.loads((ROOT/'results'/name).read_text())['rows']
PROFILES=load('all_profiles.json');BENCH=load('benchmark_large.json');PARALLEL=load('parallel_comparison.json');SMALL=load('benchmark_100.json')
COLORS=['#087c75','#d27a3f','#325f9c','#9c4568','#7963a6','#57783c','#a33831','#498895']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.labelcolor':'#173444','text.color':'#173444','axes.edgecolor':'#99a8ad','grid.color':'#e3e8e8','savefig.facecolor':'white','figure.facecolor':'white','pdf.fonttype':42})

def savefig(name):
    plt.savefig(FIG/(name+'.pdf'),bbox_inches='tight')
    plt.savefig(FIG/(name+'.png'),dpi=170,bbox_inches='tight')
    plt.close()

def label(ident):
    return {'PI-HYP-017':'Ramanujan 1103','PI-HYP-018':'Chudnovsky','PI-HYP-019':'Borwein √61','PI-CMP-002':'Growing nested construction','PI-ITR-002':'Gauss–Legendre AGM','PI-ITR-004':'Borwein quartic','PI-DIG-001':'BBP','PI-DIG-002':'Bellard','PI-ARC-010':'Half-angle, depth 1660','PI-ARC-013':'Half-angle arcsine'}.get(ident,('Image row '+ident[-1]) if ident.startswith('PI-IMG') else BYID[ident]['name'])

fig,ax=plt.subplots(figsize=(9,4.6))
ids=[f'PI-IMG-{i:03}' for i in range(1,6)]+['PI-HYP-018','PI-HYP-019']
for c,ident in zip(COLORS,ids):
    rr=[r for r in PROFILES if r['id']==ident]
    ax.plot([r['steps'] for r in rr],[r['matching_digits'] for r in rr],marker='o',ms=3,color=c,label=label(ident))
ax.set(xlabel='Step N = number of series terms',ylabel='Matching decimal digits',xticks=range(1,9),title='The five image formulas in context')
ax.grid(axis='y');ax.legend(ncol=2,fontsize=8,loc='upper left');fig.tight_layout();savefig('image_convergence')

fig,ax=plt.subplots(figsize=(9,4.8))
ids=['PI-HYP-017','PI-HYP-018','PI-HYP-019','PI-CMP-002','PI-ITR-002','PI-ITR-004']
for c,ident in zip(COLORS,ids):
    rr=[r for r in PROFILES if r['id']==ident]
    solid=[r for r in rr if not r['precision_capped']]
    ax.plot([r['steps'] for r in solid],[r['matching_digits'] for r in solid],marker='o',ms=3,color=c,label=label(ident))
    cap=[r for r in rr if r['precision_capped']]
    if cap:ax.scatter([r['steps'] for r in cap],[r['matching_digits'] for r in cap],facecolors='none',edgecolors=c,s=35)
ax.set(yscale='log',xlabel='Step N (work per step differs)',ylabel='Matching decimal digits, logarithmic axis',xticks=range(1,9),title='Term gains, deep preprocessing and iterative gains')
ax.yaxis.set_major_formatter(ScalarFormatter());ax.grid(axis='y',which='major');ax.legend(ncol=2,fontsize=8,loc='lower right');fig.tight_layout();savefig('step_convergence')

fig,axes=plt.subplots(1,2,figsize=(10,5.4),sharey=True)
timingids=['PI-HYP-018:binary','PI-ITR-002','PI-ITR-004','PI-HYP-018','PI-HYP-019','PI-IMG-005','PI-DIG-002','PI-CMP-002']
for ax,target in zip(axes,[1000,10000]):
    values=[];labels=[]
    for key in timingids:
        ident=key.split(':')[0];source=PARALLEL if ':' in key else BENCH
        rr=next(r for r in source if r['id']==ident and r['target_digits']==target and (':' not in key or r['backend']=='binary'))
        values.append(rr.get('median_compute_seconds',float('nan'))*1000);labels.append(label(ident)+(' / binary' if ':' in key else ''))
    ax.barh(range(len(values)),values,color=[COLORS[i%len(COLORS)] for i in range(len(values))],height=.65)
    ax.set(xscale='log',xlabel='Median computation time (milliseconds)',title=f'{target:,} matching digits',yticks=range(len(values)),yticklabels=labels)
    ax.grid(axis='x',alpha=.5);ax.set_axisbelow(True)
    for i,v in enumerate(values):
        if math.isfinite(v):ax.text(v*1.12,i,f'{v:.3g}',va='center',fontsize=8)
    finite=[v for v in values if math.isfinite(v)];ax.set_xlim(min(finite)*.65,max(finite)*5)
axes[0].invert_yaxis();fig.suptitle('Runtime changes the ranking',fontweight='bold');fig.tight_layout();savefig('runtime_targets')

fig,ax=plt.subplots(figsize=(9,4.2))
for c,backend,title in zip(COLORS,['recurrence','binary','parallel'],['Direct recurrence','Integer binary splitting','Binary splitting, 2 spawned workers']):
    rr=[r for r in PARALLEL if r['backend']==backend]
    ax.plot([r['target_digits'] for r in rr],[r['median_compute_seconds']*1000 for r in rr],marker='o',color=c,label=title)
ax.set(xscale='log',yscale='log',xlabel='Target matching decimal digits',ylabel='Computation time (milliseconds)',title='One identity, three implementations')
ax.set_xticks([1000,10000,19000],['1,000','10,000','19,000']);ax.grid(axis='y',which='major');ax.legend(fontsize=9);fig.tight_layout();savefig('parallel_comparison')

# Flat inventory for sorting, filtering and reuse in other applications.
with (ROOT/'Pi_Atlas_Inventory.csv').open('w',newline='',encoding='utf-8-sig') as f:
    cols=['id','name','family','step','asymptotic_digits_per_step','status','locator','source_urls','latex','parallelism','relation']
    writer=csv.DictWriter(f,fieldnames=cols);writer.writeheader()
    for e in ENTRIES:
        row={k:e.get(k,'') for k in cols};row['source_urls']=' | '.join(DATA['sources'][s]['url'] for s in e['sources'] if DATA['sources'][s]['url']);writer.writerow(row)

# Escape text only. Formula fields are already standardized LaTeX.
def esc(text):
    text=str(text).replace('π',r'\(\pi\)').replace('λ',r'\(\lambda\)').replace('√61',r'\(\sqrt{61}\)').replace('–','--').replace('—',': ')
    return ''.join({'&':r'\&','%':r'\%','#':r'\#','_':r'\_','$':r'\$','^':r'\textasciicircum{}','~':r'\textasciitilde{}'}.get(c,c) for c in text)
def ref(e):return ', '.join(r'\hyperref[src:'+s+']{'+s+'}' for s in e['sources'])
def row(ident,n):return next(r for r in PROFILES if r['id']==ident and r['steps']==n)
def prefix(ident,n):
    r=row(ident,n);return f"{r['matching_digits']:,}"+('+' if r['precision_capped'] else '')
def rate(e):return f"{e['asymptotic_digits_per_step']:.6f}" if 'asymptotic_digits_per_step' in e else 'Nonconstant / see entry'
def metric_table(ids):
    out=r'\begin{tabular}{lrrrr}\toprule Formula & $N=1$ & $N=2$ & $N=4$ & $N=8$\\\midrule'+'\n'
    for ident in ids:out+=esc(ident)+ ' & '+' & '.join(prefix(ident,n) for n in [1,2,4,8])+r'\\'+'\n'
    return out+r'\bottomrule\end{tabular}\par'
def timevalue(r):
    if r.get('median_compute_seconds') is None:return 'Not reached'
    return f"{r['median_compute_seconds']*1000:.3f}"
def math_for_report(e):
    tex=e['latex']
    if e['kind']=='machin':
        left,right=tex.split(r',\qquad ')
        tex=r'\begin{gathered}'+left+r',\\'+right+r'\end{gathered}'
    elif e['kind']=='halfangle':
        tex=r'\begin{gathered}\pi=2^{m+2}\sum_{n=0}^{\infty}\frac{(-1)^na_m^{2n+1}}{2n+1},\\a_0=1,\qquad a_{j+1}=\frac{a_j}{1+\sqrt{1+a_j^2}}.\end{gathered}'
    return tex

parts=[r'''\documentclass[10pt,letterpaper]{article}
\usepackage[margin=0.78in,headheight=15pt]{geometry}
\usepackage{amsmath,amssymb,graphicx,booktabs,longtable,array,xcolor,hyperref,needspace,fancyhdr}
\definecolor{ink}{HTML}{173444}\definecolor{teal}{HTML}{087C75}\definecolor{muted}{HTML}{53666F}
\hypersetup{colorlinks=true,linkcolor=teal,urlcolor=teal,pdftitle={Pi Atlas: convergence and computation},pdfauthor={Math project}}
\pagestyle{fancy}\fancyhf{}\fancyhead[L]{\small\textcolor{muted}{PI ATLAS / EDITION 01}}\fancyhead[R]{\small\textcolor{muted}{4 December 2026}}\fancyfoot[R]{\thepage}
\setlength{\parindent}{0pt}\setlength{\parskip}{6pt}\setlength{\emergencystretch}{3em}
\renewcommand{\arraystretch}{1.18}\setcounter{tocdepth}{1}
\newsavebox{\formulaBox}
\newcommand{\formula}[1]{\par\sbox{\formulaBox}{$\displaystyle #1$}\begin{center}\ifdim\wd\formulaBox>\linewidth\resizebox{\linewidth}{!}{\usebox{\formulaBox}}\else\usebox{\formulaBox}\fi\end{center}}
\newcommand{\field}[2]{\textbf{#1}\ #2\par}
\begin{document}
\thispagestyle{empty}
{\Large\textcolor{teal}{MATH / RESEARCH EDITION 01}}\par\vspace{1cm}
{\fontsize{40}{44}\selectfont\bfseries\textcolor{ink}{Pi Atlas}}\par\vspace{0.3cm}
{\LARGE Convergence and computation}\par\vspace{0.8cm}
{\large A sourced inventory, mathematical comparison,\par and executable verification laboratory}\par\vspace{1cm}
\begin{tabular}{@{}lll@{}}\Huge 58 & \Huge 9 & \Huge 24\\
Executable entries & Catalogue families & Source records
\end{tabular}\par\par\vspace{1cm}
This edition compares the decimal digits gained by a defined approximation step and the measured time needed to deliver a verified digit target. Every catalogue entry has a stable identifier, a LaTeX formula, an explicit step convention, sources, implementation and accuracy checks.

All five formulas in the supplied image have exact algebraic counterparts in Campbell, Cooper and Ye's 2026 tables. The conversation's nested construction is also implemented, with an elementary error bound and its radical setup included in runtime.

The inventory is broad but finite. Related family members are retained and labelled. Fifty-eight entries do not mean fifty-eight unrelated mechanisms or fifty-eight new discoveries.
\vfill
\textcolor{muted}{Research date: 4 December 2026, America/Whitehorse.\\Measurements: shared Linux host; Python 3.12.16; mpmath 1.3.0.\\Companion application: local browser interface and command-line tools.}
\newpage\tableofcontents\newpage
\section{Findings and scope}
The mathematical and computational rankings differ. The Borwein quadratic-field series gains about 24.956 decimal digits per term, Chudnovsky about 14.182, and the strongest of the five image rows about 13.850. The growing nested construction starts near one thousand digits per joint step because its first step already includes 1,659 radical updates. Borwein's quartic iteration eventually gains much more precision per iteration, with approximately four times as many digits after each update.

For the implemented code at the measured digit targets, integer binary splitting materially improves Chudnovsky's runtime. At 10,000 matching digits it takes about 12 milliseconds in the recorded run. Two spawned workers take about 125 milliseconds, including startup and result transfer. That result identifies a small-workload overhead, not a limit on parallel algorithms at large scale.

The supplied image is the identification source for PI-IMG-001 through PI-IMG-005. Their exact literature correspondence is Table 7 of Campbell, Cooper and Ye, level 2, with table indices 7, 15, 23, 35 and 71 [\hyperref[src:S24]{S24}]. The table itself cites earlier sources for the entries 7, 15 and 35. Historical first appearance has not been settled by this investigation.

\subsection*{Coverage}
The catalogue includes elementary sums, products, a continued fraction, six Machin-like angle decompositions, reduced-argument and transformed inverse-trigonometric series, all seventeen explicit series in Ramanujan's 1914 paper, Chudnovsky, a Borwein quadratic-field series, Guillera's inverse-square series, all five image rows, BBP and Bellard series, four iterations, two conversation combinations, a parametric expansion and three integral evaluations.

Sources include original papers, author manuscripts, NIST's DLMF and recent work on nested radicals, Chebyshev-based convergence and algorithmic Ramanujan--Sato construction. A formula family can contain infinitely many members. Exhaustiveness is therefore not claimed. Higher modular levels, large algebraic coefficients, more continued fractions and further quadrature schemes remain expansion areas.

\subsection*{Identifiers}
\begin{tabular}{@{}lp{4.8in}@{}}\toprule Prefix & Meaning\\\midrule
PI-CLS & Classical sums, products and continued fractions\\
PI-ARC & Inverse-trigonometric formulas and transformations\\
PI-HYP & Hypergeometric and related factorial series\\
PI-IMG & The five supplied image formulas, in top-to-bottom order\\
PI-DIG & Series with digit-oriented representations\\
PI-ITR & Iterative algorithms\\
PI-CMP & Combinations developed in the conversation\\
PI-PAR & Parameter-dependent expansion\\
PI-INT & Integral identities with a specified numerical rule\\\bottomrule
\end{tabular}\par
IDs are never rankings. Backends and parameter presets keep the same ID. A future correction should retain the record and its history rather than silently renumbering it.

\section{What a digit count and a step mean}
Let $p_N$ be a formula's computed approximation at step $N$. Two useful measures are
\begin{align}
d_N&=\max\left\{0,\left\lfloor-\log_{10}|p_N-\pi|\right\rfloor\right\},\label{eq:accuracy}\\
c_N&=\max\left\{d\in\mathbb{Z}_{\geq0}:\left\lfloor10^dp_N\right\rfloor=\left\lfloor10^d\pi\right\rfloor\right\}.\label{eq:prefix}
\end{align}
For $c_N$, the integer parts must agree; if they do not, the application reports zero matching fractional digits. The empty-set case is assigned zero. A zero error in exact mathematics would give infinite accuracy, but finite-precision arithmetic is never treated as evidence of that event.

$c_N$ counts the shared decimal prefix after the point. $d_N$ measures the size of the absolute error. A carry or decimal boundary can make them differ. Neither is automatically the count of correctly rounded decimal places. The application reports an exact prefix count within its verification cap and a conservative integer $d_N$ based on an exact rational upper bound for the computed value's error. Its continuous accuracy score and displayed decimal error bound are rounded for readability.

The working-precision cap is 15 digits below the selected decimal precision. A plus sign or hollow chart marker means at least that many digits were verified; it is not a convergence plateau. Each graph point is freshly evaluated, not obtained by reading a stored decimal expansion of pi.

\subsection*{Step conventions}
For an ordinary series, $N$ is the number of included summands. A Machin step includes one term from each component angle. A factorial series is inverted after the sum. An iteration includes its prescribed roots and products. A nested step uses $N$ terms in each inner and outer sum, together with the declared radical depth. For quadrature, the panel convention is part of the record. These are comparisons of named approximants, not equal-work increments.

For a series with a nonzero limiting term ratio $q$, the asymptotic gain is usually $-\log_{10}|q|$ decimal accuracy digits per term, with logarithmic or constant corrections. Multiplication by a constant or taking a smooth reciprocal changes the error constant but not that limiting gain. Iterative order $p>1$ instead gives approximately $d_{N+1}\sim p\,d_N$. Digit growth proportional to $N^2$ is a different property from an iteration that squares the error.

\section{The five supplied image formulas}
Write every row in the same form:
\begin{equation}
\frac1\pi=\frac1K\sum_{n=0}^{\infty}\frac{(4n)!}{(n!)^4}\frac{A+Bn}{D^n}.\label{eq:image}
\end{equation}
The catalogue preserves each image's constants and factorization in executable parameters. The displayed algebra may be simplified without changing the identity. The coefficient ratio has limit $256$, giving the gain $\log_{10}(D/256)$.

\begin{center}\begin{tabular}{@{}lrr@{}}\toprule ID & Table index $\nu$ & Digits / term\\\midrule
''']
for i,nu in enumerate([7,15,23,35,71],1):parts.append(f"PI-IMG-{i:03} & {nu} & {rate(BYID[f'PI-IMG-{i:03}'])}"+r'\\'+'\n')
parts.append(r'''\bottomrule\end{tabular}\par\end{center}
\subsection*{Exact source correspondence}
To avoid overloading the approximation step $N$, denote the paper's table index by $\nu$. Equation (2.13), the coefficient identity following (3.4), and Table 4 of [\hyperref[src:S24]{S24}] give, at level 2,
\begin{equation}
\sum_{n=0}^{\infty}\frac{(4n)!}{(n!)^4}(n+\lambda)X^n
=\frac{1}{\pi\sqrt{2\nu}\sqrt{1-256X}}.
\end{equation}
For each row, the supplied symbolic check establishes
\begin{equation}
D=X^{-1},\qquad \frac AB=\lambda,\qquad
\left(\frac BK\right)^2=2\nu\left(1-\frac{256}{D}\right),\qquad B,K>0.
\end{equation}
Substitution yields equation \eqref{eq:image}. All fifteen algebraic equalities pass, and the positive signs resolve the square-root choice. This connects the image to a published identity; it is stronger evidence than a long decimal agreement. It does not reconstruct the paper's modular proof or establish who first discovered the formulas.

The independent numerical implementation also checks at least 500 matching digits for each row. The exact expressions and reproduction script are included in the application package.
\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{figures/image_convergence.pdf}\caption{The image rows and two comparison series. All points use the matching-prefix metric.}\end{figure}
\clearpage
\section{Precision gained at successive steps}
''')
parts.append(metric_table(['PI-HYP-017','PI-HYP-018','PI-HYP-019','PI-IMG-005','PI-CMP-002','PI-ITR-002','PI-ITR-004']))
parts.append(r'''
\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{figures/step_convergence.pdf}\caption{The large separation requires a logarithmic digit axis. Hollow markers are verification caps at 19,985 digits and are not joined as a flat curve.}\end{figure}
The nested construction's step-one result has 998 matching fractional digits and 999 absolute accuracy digits. This is the distinction in equations \eqref{eq:accuracy} and \eqref{eq:prefix}, not an inconsistency. Its preset spends many radical operations before that first displayed point. The quartic sequence later overtakes it, and the cap prevents this edition's plot from displaying the quartic method's full subsequent gain.

A seemingly arbitrary digits-per-step advantage can be created by moving work into coefficients, initialization or a growing step definition. That can be a useful mathematical construction. A fair experiment must state what is moved, how it is computed, and whether it is included in runtime. The lab exposes the depth parameters and includes coefficient setup in every fresh computation.

\section{Time to a verified digit target}
A target run uses working precision equal to the target plus 40 decimal digits, with a minimum of 50. It tries step counts $1,2,4,8,\ldots$ until the prefix target is reached or the budget is spent. The sufficient step count is not necessarily the smallest. The reported compute time is the median of up to three fresh evaluations at that count; the number of completed repeats is recorded. Search and independent checking are separate costs.

Timings are wall-clock measurements with Python's \texttt{perf\_counter}. Formula setup, including algebraic constants and deep radical chains, is included. The reference enclosure is excluded from compute time and has its own measurement. A reused reference cache can make later checks cheaper. The shared host reports Intel Xeon Platinum 8573C, x86-64 and nine logical CPUs to this process. These are implementation measurements, not hardware-independent rankings or predictions for the user's machine.

\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{figures/runtime_targets.pdf}\caption{Selected successful target runs. Times are milliseconds on a logarithmic axis and include setup. Binary splitting has a separate Chudnovsky backend.}\end{figure}
''')
parts.append(r'\begin{center}\begin{tabular}{@{}lrr@{}}\toprule Formula / backend & 1,000 digits (ms) & 10,000 digits (ms)\\\midrule'+'\n')
for key in timingids:
    ident=key.split(':')[0];src=PARALLEL if ':' in key else BENCH
    rr=[next(r for r in src if r['id']==ident and r['target_digits']==t and (':' not in key or r['backend']=='binary')) for t in [1000,10000]]
    parts.append(esc(ident+(' / binary' if ':' in key else ''))+' & '+' & '.join(timevalue(r) for r in rr)+r'\\'+'\n')
parts.append(r'''\bottomrule\end{tabular}\par\end{center}
The 100-digit sweep attempted all 58 entries. ''')
parts.append(f"{sum(r['status']=='target reached' for r in SMALL)} reached that target within the recorded budget; the remainder are retained with explicit unsuccessful-target results. ")
parts.append(r'''Ordinary sums and products can be mathematically valid yet unusable for that target under a short budget. Failure to reach the target is not failure of the identity.

The broad sweep used about 1.5 seconds per entry, with two supplemental entries allowed 2 seconds. Selected large-target runs used 12 seconds. The deep radical presets were rerun with 120 seconds to obtain complete 10,000-digit measurements. These budgets limit the search, including verification. Runtime checks occur at intervals and a single arithmetic operation or reference calculation may overrun the nominal budget. The interface's stop command stops between computations.

The precision-by-step dataset varies working precision to reveal each method's mathematical behavior. Its per-point runtime is therefore not an equal-precision benchmark. Use the target dataset for the runtime comparison. No claim of the fastest possible implementation is attached to these direct recurrences.

\section{Where parallelism helps, and what is implemented}
\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{figures/parallel_comparison.pdf}\caption{Chudnovsky on the same mathematical identity. Two spawned workers include startup, data transfer, merge and shutdown. At 19,000 digits the recurrence run completed one timed sample before its budget; the other plotted cases have three.}\end{figure}
Chudnovsky has three implemented backends: a direct term recurrence, an exact-integer binary-splitting tree, and a two-process split of that tree. The latter is real parallel execution, not a simulated speedup. At the measured targets through 19,000 digits, serial splitting wins over the spawned version. A larger workload or a persistent worker pool can change the balance; that crossover was not measured here.

\begin{tabular}{@{}p{1.35in}p{2.2in}p{2.55in}@{}}\toprule Family & Natural parallel work & Limitation or opportunity\\\midrule
Factorial / hypergeometric & Independent summation intervals; binary-splitting subtrees & Exact coefficient structure and multiplication library matter. Only Chudnovsky has optimized tree backends here.\\
Machin-like & Separate angles and blocks within each angle & Small terms and process overhead can dominate.\\
BBP / Bellard & Separate digit blocks or rational components & Remote hexadecimal access is a different output goal from a decimal prefix.\\
Products / quadrature & Product trees; independent quadrature samples & Reduction, rounding and integrand cost remain.\\
AGM / Borwein iterations & Parallel arithmetic inside large roots and products & The outer iteration chain depends on prior values.\\
Nested half-angle & Separate experiments or final polynomial blocks & The radical chain is sequential; caching changes the timing question.\\\bottomrule
\end{tabular}\par

Record-scale pi software uses large-integer multiplication, binary splitting, memory planning and specialized verification. Bellard's discussion [\hyperref[src:S03]{S03}] describes practical issues beyond a term count. In standard complexity notation with multiplication cost $M(d)$, AGM-type methods admit bounds of order $M(d)\log d$, while common hypergeometric binary-splitting analyses give $M(d)\log^2d$. These are algorithmic comparisons under their stated arithmetic models, not fitted complexity laws for this Python program. Constants, locality, storage and implementation can reverse finite-size rankings.

No GPU backend is included. A GPU is not automatically effective for a serial chain of arbitrary-precision roots; exploiting it would require an arithmetic strategy, not just distributing Python loop iterations.

\section{The conversation constructions, derived}
\subsection{Euler--Machin combination: PI-ARC-009}
Euler's expansion, valid for the real arguments used here, is
\begin{equation}
\arctan x=\sum_{n=0}^{\infty}\frac{4^n(n!)^2}{(2n+1)!}\frac{x^{2n+1}}{(1+x^2)^{n+1}}.
\end{equation}
Insert $x=1/5$ and $x=1/239$ into Machin's identity. Collecting the two series gives the single statement
\begin{equation}
\boxed{\pi=\sum_{n=0}^{\infty}\frac{2^{n+1}(n!)^2}{(2n+1)!}
\left(\frac{20}{13^{n+1}}-\frac{239}{28561^{n+1}}\right).}
\end{equation}
The dominant ratio is $1/26$, so the limiting gain is $\log_{10}26\approx1.414973$ digits per paired term. This is a valid transformation and combination, with no established historical novelty claim.

\subsection{Arbitrarily small reduced arguments: PI-ARC-010}
Define the stable half-angle map
\begin{equation}
f(x)=\frac{x}{1+\sqrt{1+x^2}},\qquad a_j=f^{\circ j}(1).
\end{equation}
The tangent half-angle identity proves $a_j=\tan(\pi/2^{j+2})$, but the computation uses only $a_0=1$ and radicals. Pi is not an input. Also $0<a_j\leq2^{-j}$, because $f(x)\leq x/2$ for $x\geq0$.

For every fixed integer $m\geq0$,
\begin{equation}
\pi=2^{m+2}\sum_{n=0}^{\infty}\frac{(-1)^na_m^{2n+1}}{2n+1},\qquad
|e_{N,m}|\leq\frac{2^{m+2}a_m^{2N+1}}{2N+1}.
\end{equation}
Larger $m$ gives an arbitrarily large asymptotic gain per Taylor term. The preset $m=1660$ gives approximately 999.629406 digits per term, after 1,660 radical updates. A formula that writes $\tan(\pi/2^{1662})$ as its unexplained coefficient would instead be circular as a method for calculating pi. The radical recurrence removes that circularity.

\subsection{An infinite series inside an infinite series: PI-CMP-001}
The earlier assistant's final displayed expression was not present in the supplied conversation text. The following two entries reconstruct the visible half-angle and nested-series description, with all coefficients and truncation conventions made explicit here.
The same half-angle map has a binomial expansion
\begin{equation}
h(b)=\frac{\sqrt{1+b^2}-1}{b}
=\sum_{k=1}^{\infty}\frac{(-1)^{k-1}(2k)!b^{2k-1}}{4^k(k!)^2(2k-1)}.
\end{equation}
For the positive reduced arguments in the preset, both series converge absolutely. With $b=a_{m-1}$, inserting $h(b)$ into the arctangent expansion gives a literal nested infinite series. For an executable sequence, replace both sums by their first $N$ terms. That joint truncation has limiting gain $-2\log_{10}b$, about 999.027346 digits per step when $m=1660$. It is not legitimate to ignore the inner truncation when reporting convergence.

\subsection{Growing the depth: PI-CMP-002}
The requested single formula, with the map $f$ defined above, is
\formula{\boxed{\pi=\lim_{N\to\infty}2^{N+1661}\sum_{n=0}^{N-1}\frac{(-1)^n}{2n+1}
\left[\sum_{k=1}^{N}\frac{(-1)^{k-1}(2k)!\bigl(f^{\circ(N+1658)}(1)\bigr)^{2k-1}}{4^k(k!)^2(2k-1)}\right]^{2n+1}.}}
Here $f^{\circ j}$ means applying $f$ exactly $j$ times. Let $L=N+c$, where the default is $c=1658$, and put $b=f^{\circ L}(1)$. Let $h_N(b)$ denote the first $N$ binomial terms. The finite expression $P_N$ obeys
\begin{equation}\boxed{|\pi-P_N|\leq\left(1+\frac{4^{1-N}}{2N+1}\right)4^{-N(N+c)}.}\label{eq:nestedbound}\end{equation}
To prove this, use $b\leq2^{-L}$ and the alternating-binomial remainder. Its first omitted coefficient has magnitude at most $1/8$, for every $N\geq1$, so
\begin{equation}
0<h_N(b)\leq b/2,\qquad |h_N(b)-h(b)|\leq b^{2N+1}/8.
\end{equation}
Since the derivative of arctangent is at most 1 on the real line, the scaled inner error is at most
\begin{equation}
2^{L+3}|\arctan h_N(b)-\arctan h(b)|\leq4^{-LN}.
\end{equation}
The outer alternating remainder contributes at most
\begin{equation}
\frac{2^{L+3}(b/2)^{2N+1}}{2N+1}\leq
\frac{4^{1-N}}{2N+1}\,4^{-LN}.
\end{equation}
Their sum proves \eqref{eq:nestedbound}. The bound concerns exact arithmetic; the lab separately checks the finite-precision output. The digit guarantee grows quadratically in $N$, rather than giving a constant digits-per-step slope.

A telescoping restatement $\pi=P_1+\sum_{N=1}^{\infty}(P_{N+1}-P_N)$ is also valid because $P_N\to\pi$. It is a representation of the same approximants, not an additional independent entry. A faster-growing depth schedule can force a faster nominal step rate, while increasing work inside the step.

\subsection{What the combination establishes}
The construction and its error bound are concrete mathematical results for this implementation. Its components are standard half-angle, binomial and inverse-trigonometric identities. Related literature includes Abrarov and Quine, Brent, and Cho and coauthors [\hyperref[src:S10]{S10}, \hyperref[src:S16]{S16}, \hyperref[src:S17]{S17}]. The search does not establish historical originality of this exact arrangement. A meaningful novelty investigation would compare equivalent transformations and approximation sequences, not only search for an identical printed expression.

\section{Accuracy verification and mathematical checks}
The numerical engine does not read a stored pi string, call a pi constant to construct its answers, or use the verification reference as a formula input. Each result is checked against a separate integer interval from Machin's identity.

Take $D=10^w$. For each $q\in\{5,239\}$, form alternating integers
\begin{equation}
S_q=\sum_{n=0}^{M_q-1}(-1)^n
\left\lfloor\frac{D}{(2n+1)q^{2n+1}}\right\rfloor,
\end{equation}
stopping when the next floor is zero. The discarded fractional parts contribute less than $M_q$ units, and the alternating tail less than one unit. Therefore
\begin{equation}
\left|D\arctan(1/q)-S_q\right|\leq M_q+1.
\end{equation}
With $C=16S_5-4S_{239}$ and $R=16(M_5+1)+4(M_{239}+1)$,
\begin{equation}
\frac{C-R}{D}\leq\pi\leq\frac{C+R}{D}.
\end{equation}
The finite binary floating-point answer is converted to an exact rational. Decimal prefixes are then compared by integer arithmetic against both interval endpoints. The maximum distance to either endpoint bounds its actual error. Integer absolute-digit counts are checked with exact powers of ten, so floating logarithms cannot round a boundary upward.

This checks the computed value, not only its symbolic truncation. For Machin's own catalogue entry the verifier is a separate exact implementation of the same identity. The reference is also checked against an AGM computation through a different identity, to avoid treating same-identity agreement as full independence.

The validation suite covers every entry, all seventeen Ramanujan transcriptions, the five image rows to 500 digits, recurrence versus binary splitting, spawned-worker results, quartic/AGM equivalence, nested error bounds, finite-precision caps, invalid parameters and remote hexadecimal blocks. Small-step prefix counts need not be monotone, so tests compare meaningful distant truncations using error size.

\subsection*{A rejected control from the earlier discussion}
Multiplying an arctangent series by a huge factor while dividing its argument by that factor does not preserve Machin's identity. For $K\to\infty$,
\begin{equation}
16K\arctan\frac1{5K}-4K\arctan\frac1{239K}
\longrightarrow\frac{16}{5}-\frac4{239}=\frac{3804}{1195}\ne\pi.
\end{equation}
The extremely small summands can converge rapidly to the wrong number. This expression is a negative control, excluded from the valid catalogue. The test suite detects its failure.

\section{Using and extending the demonstrator}
Extract the entire package and open \texttt{Start\_Pi\_Atlas.cmd} on Windows with Python 3.10 or later installed. It opens a local browser interface at \texttt{http://127.0.0.1:8765}. On Linux or macOS run \texttt{python3 app.py serve}. Multiprecision arithmetic and KaTeX are bundled. No internet connection or package download is required to run the application.

The four tabs provide catalogue calculations, precision-versus-step graphs, digit-target benchmarks and remote hexadecimal extraction. Formula records expose their sources, LaTeX and step conventions. Results export to CSV or JSON. The packaged examples can be loaded without rerunning them.

The BBP generator can return a remote hexadecimal block without computing the prior prefix. Its independent checker deliberately computes an enclosure for the prefix and reports that additional time separately. This demonstrates random digit access; it is not a claim of random decimal-digit access or a faster way to obtain an entire decimal expansion.

\subsection*{Reproduction commands}
\begin{verbatim}
python app.py run PI-IMG-005 --steps 8 --dps 200
python app.py run PI-CMP-002 --steps 2 --dps 2100
python app.py run PI-HYP-018 --steps 80 --dps 1100 --backend binary
python app.py hex --position 1000 --count 16
python -m unittest discover -s tests -v
\end{verbatim}
\texttt{catalogue.json} is the shared source for the app and documentation. \texttt{build\_catalogue.py} regenerates the catalogue; \texttt{build\_report.py} regenerates charts, the CSV inventory and LaTeX report. The optional symbolic source check uses SymPy. Authoring needs Matplotlib and a LaTeX installation; runtime does not. Exact package versions and licensing are retained with the bundled dependencies.

\subsection*{Next research experiments}
\begin{enumerate}
\item Add higher-level Ramanujan--Sato series from source tables with the same explicit coefficient, provenance and verification requirements. Compare algebraic degree and coefficient cost against digits per term.
\item Add exact quadratic-field binary splitting for the image and Borwein series. This is a fairer computational comparison with optimized Chudnovsky than their present floating recurrences.
\item Benchmark persistent workers and larger targets to locate actual parallel crossovers. Measure peak memory and distinguish cold startup from amortized repeated work.
\item Add adaptive precision and bit-burst argument reduction. Measure whether fewer deep roots at full precision can make the nested construction more practical.
\item Evaluate suggested combinations with an error bound, exact provenance comparison and a defined output goal. Preserve unsuccessful candidates and equivalent forms as evidence rather than counting them as discoveries.
\end{enumerate}

\clearpage\section{Complete executable catalogue}
All 58 records follow the same structure. $N$ is the approximation step. A rising factorial is $(a)_n=a(a+1)\cdots(a+n-1)$, with $(a)_0=1$. All square roots and real cube roots use the indicated positive real branch. Numeric gains refer to default parameters. Every row includes the measured matching-prefix counts at steps 1, 2, 4 and 8; a plus sign denotes the verification cap.
''')
for e in ENTRIES:
    parts.append(r'\needspace{18\baselineskip}\subsection*{'+esc(e['id']+' | '+e['name'])+r'}\label{'+e['id']+'}\n')
    parts.append(r'\formula{'+math_for_report(e)+'}\n')
    parts.append(r'\field{Step:}{'+esc(e['step'])+'}\n')
    parts.append(r'\field{Convergence:}{$'+e['convergence']+'$'+(' Default gain: '+rate(e)+' digits per step.' if 'asymptotic_digits_per_step' in e else '')+'}\n')
    params={k:v for k,v in e['params'].items() if k in ['depth','offset','lambda']}
    if params:parts.append(r'\field{Default parameters:}{'+esc(', '.join(k+' = '+str(v) for k,v in params.items()))+'}\n')
    parts.append(r'\field{Measured prefixes:}{$N=1,2,4,8$: '+', '.join(prefix(e['id'],n) for n in [1,2,4,8])+' digits.}\n')
    parts.append(r'\field{Identified at:}{'+ref(e)+'. '+esc(e['locator'])+'}\n')
    parts.append(r'\field{Parallelism:}{'+esc(e['parallelism'])+'}\n')
    if not e['relation'].startswith('Distinct catalogue entry'):parts.append(r'\field{Relationship:}{'+esc(e['relation'])+'}\n')
    parts.append(r'\field{Evidence:}{'+esc(e['status'])+'}\n'+r'\vspace{6pt}\hrule\vspace{6pt}'+'\n')
parts.append(r'\clearpage\section{Source register}\label{sources}\setlength{\parskip}{4pt}'+'\n')
parts.append('Sources are linked from each catalogue record. Locators identify the actual formula or derivation used. Supplemental sources and research leads are retained explicitly; their presence does not add executable entries. Accessed during this research edition on 4 December 2026.\n')
for sid,s in DATA['sources'].items():
    parts.append(r'\needspace{4\baselineskip}\par\vspace{6pt}\phantomsection\label{src:'+sid+r'}\textbf{'+sid+'}\n\n'+esc(s['title'])+'. '+esc(s['note'])+'\n\n')
    if s['url']:parts.append(r'\url{'+s['url']+'}\n')
parts.append(r'\end{document}'+'\n')
(DOC/'Pi_Atlas_Report.tex').write_text(''.join(parts),encoding='utf-8')
print('Wrote LaTeX report, four chart pairs, and CSV inventory.')
