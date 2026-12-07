"""Authoring source for the curated catalogue. Run to regenerate catalogue.json."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCES = {
 'S01': ['Ramanujan, Modular equations and approximations to pi (1914)', 'https://ramanujan.sirinudi.org/Volumes/published/ram06.html', 'Original paper, re-typeset transcription; equations 28–44.'],
 'S02': ['Bailey, A catalogue of mathematical formulas involving pi (2021/2022)', 'https://www.davidhbailey.com/dhbpapers/pi-formulas.pdf', 'Author manuscript; discovery index and algorithm definitions.'],
 'S03': ['Bellard, Computation of 2700 billion decimal digits of Pi (2010)', 'https://bellard.org/pi/pi2700e9/pipcrecord.pdf', 'Sections 2–3: Chudnovsky, binary splitting, parallel execution and verification.'],
 'S04': ['Bailey, The BBP Algorithm for Pi (2006)', 'https://www.davidhbailey.com/dhbpapers/bbp-alg.pdf', 'Formula 1 and digit extraction.'],
 'S05': ['Bellard, A new formula to compute the nth binary digit of pi (1997)', 'https://bellard.org/pi/pi_bin/pi_bin.html', 'Equations 1 and 5.'],
 'S06': ['NIST DLMF, Inverse trigonometric functions', 'https://dlmf.nist.gov/4.24', 'Equations 4.24.1 and 4.24.3, plus angle addition.'],
 'S07': ['NIST DLMF, Zeta function at integer arguments', 'https://dlmf.nist.gov/25.6', 'Equation 25.6.1.'],
 'S08': ['Brink, Nilakantha’s accelerated series for pi (2015)', 'https://www.impan.pl/shop/publication/transaction/download/product/91166', 'Equations 1–4, including the accelerated factorial series.'],
 'S09': ['Brent, The Borwein brothers, Pi and the AGM (2018, revised 2021)', 'https://arxiv.org/abs/1802.07558', 'Error bounds and equivalence of one quartic step and two AGM steps.'],
 'S10': ['Brent, Fast algorithms for high-precision computation of elementary functions', 'https://maths-people.anu.edu.au/~brent/pd/RNC7-Brent.pdf', 'Argument reduction and arctangent power series.'],
 'S11': ['Borwein project, Ramanujan type series', 'https://www.cecm.sfu.ca/organics/papers/borwein/paper/html/local/omlink9/html/node1.html', 'Class-number-two context; explicit constants cross-checked in S24.'],
 'S12': ['Bailey and Borwein authors, expanded Ramanujan paper', 'https://www.cecm.sfu.ca/~pborwein/PAPERS/P40_ORGANICS.pdf', 'Supplemental archival scan; the executable constants were checked against S24.'],
 'S14': ['Saha and Sinha, Field theory expansions of string theory amplitudes (2024)', 'https://arxiv.org/html/2401.05733v4', 'Supplement, section IV; parametric pi representation.'],
 'S15': ['Rosengren, String theory amplitudes and partial fractions (2025)', 'https://link.springer.com/article/10.1007/s11139-025-01080-z', 'Mathematical treatment of the parametric identities.'],
 'S16': ['Abrarov and Quine, A formula for pi involving nested radicals (2016/2018)', 'https://arxiv.org/abs/1610.07713', 'Related half-angle and nested-radical constructions.'],
 'S17': ['Cho et al., Chebyshev polynomials boost the pi-series convergence (2025)', 'https://link.springer.com/article/10.1007/s40042-025-01356-z', 'Related variable-depth constructions; not a priority claim for our particular nesting.'],
 'S18': ['Elementary derivations in this report', '', 'Half-angle and nested-series constructions; no historical novelty claim.'],
 'S19': ['NIST DLMF, Continued fractions', 'https://dlmf.nist.gov/4.25', 'Inverse tangent continued fraction; standard elementary identities.'],
 'S20': ['NIST DLMF, Integral representations of the error function', 'https://dlmf.nist.gov/7.7', 'Gaussian integral context. Integral identities in the catalogue are also derived directly.'],
 'S21': ['Hemmecke, Paule and Radu, Computer-assisted construction of Ramanujan–Sato series (2026)', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12946297/', 'Research frontier and algebraic construction, not an additional counted runnable formula.'],
}

SOURCES['S22']=['Guillera, Some binomial series obtained by the WZ-method (2002; arXiv 2005)','https://arxiv.org/pdf/math/0503345','Section 3, final k=0 identities for 1/pi squared.']
SOURCES['S23']=['Khrushchev, A recovery of Brouncker’s proof (2006)','https://ddd.uab.cat/record/5124?ln=en','Brouncker continued fraction and its relation to Euler’s transformation.']
SOURCES['S24']=['Campbell, Cooper and Ye, Quadratic irrational analogues of Ramanujan’s series for 1/pi (2026)','https://arxiv.org/pdf/2602.09352','Theorem 2.4; Tables 5–11; levels 1–4. Tables are audited row by row, including divergent and duplicate cases. Also supplies higher-level coefficient formulas.']
entries=[]
def add(code,name,kind,latex,source,locator,step,rate,params=None,**extra):
    item=dict(id='PI-'+code,name=name,family=code.split('-')[0],kind=kind,latex=latex,sources=source.split(','),locator=locator,step=step,convergence=rate,params=params or {},status='published identity; numerical implementation checked',parallelism='Independent blocks can be summed in parallel; recurrence dependencies remain inside each block.',relation='Distinct catalogue entry; family membership is not a claim of mathematical independence.')
    item.update(extra);entries.append(item)

add('CLS-001','Madhava–Gregory–Leibniz','leibniz',r'\pi=4\sum_{n=0}^{\infty}\frac{(-1)^n}{2n+1}','S06,S08','DLMF 4.24.3 at z=1','N summands',r'|e_N|=\Theta(N^{-1})',error_latex=r'|e_N|\leq \frac{4}{2N+1}')
add('CLS-002','Nilakantha alternating series','nilakantha',r'\pi=3+4\sum_{n=1}^{\infty}\frac{(-1)^{n+1}}{(2n)(2n+1)(2n+2)}','S08','Equation 2','N corrections after 3',r'|e_N|=\Theta(N^{-3})',error_latex=r'|e_N|\leq\frac{4}{(2N+2)(2N+3)(2N+4)}')
add('CLS-003','Basel square-root series','basel',r'\pi=\sqrt{6\sum_{n=1}^{\infty}\frac{1}{n^2}}','S07','25.6.1','N summands',r'|e_N|=\Theta(N^{-1})')
add('CLS-004','Alternating zeta square-root series','eta',r'\pi=\sqrt{12\sum_{n=1}^{\infty}\frac{(-1)^{n-1}}{n^2}}','S07','25.6.1; separate even and odd summands','N summands',r'|e_N|=\Theta(N^{-2})',relation='Alternating rearrangement derived from the Basel identity.')
add('CLS-005','Wallis product','wallis',r'\pi=2\prod_{n=1}^{\infty}\frac{4n^2}{4n^2-1}','S02','Formula 10','N product factors',r'|e_N|=\Theta(N^{-1})',parallelism='Product tree can be split across workers.')
add('CLS-006','Viete radical product','viete',r'\pi=\frac{2}{\prod_{j=1}^{\infty}(r_j/2)},\qquad r_0=0,\quad r_{j+1}=\sqrt{2+r_j}','S06','Repeated cosine half-angle and sin(x)/x limit; elementary derivation','N radicals and factors',r'|e_N|=\Theta(4^{-N})',parallelism='Radical chain is sequential; product can be reduced in parallel.')
add('CLS-007','Brouncker continued fraction','brouncker',r'\pi=\frac{4}{1+\cfrac{1^2}{2+\cfrac{3^2}{2+\cfrac{5^2}{2+\cdots}}}}','S19','Classical Brouncker fraction; finite continuants evaluated explicitly','N odd-square numerators',r'|e_N|=\Theta(N^{-1})',parallelism='Sequential backward evaluation; matrix-product tree is an alternative.')

machins=[('Euler two-angle',[(4,2),(4,3)],'Formula 2'),('Machin',[(16,5),(-4,239)],'Formula 3'),('Dase three-angle',[(4,2),(4,5),(4,8)],'Formula 4'),('Ferguson three-angle',[(12,4),(4,20),(4,1985)],'Formula 5'),('Kanada four-angle A',[(48,49),(128,57),(-20,239),(48,110443)],'Formula 6'),('Kanada four-angle B',[(176,57),(28,239),(-48,682),(96,12943)],'Formula 7')]
for j,(name,pairs,loc) in enumerate(machins,1):
    terms=''.join(('+' if c>0 and i else '')+str(c)+r'\arctan\!\frac{1}{'+str(q)+'}' for i,(c,q) in enumerate(pairs))
    add(f'ARC-{j:03}',name,'machin',r'\pi='+terms+r',\qquad \arctan x=\sum_{n=0}^{\infty}\frac{(-1)^nx^{2n+1}}{2n+1}','S02,S06',loc,'N Taylor terms in EACH angle',r'-2\log_{10}(\max_j|x_j|)\ \mathrm{digits/step}',{'angles':pairs},parallelism='Angles and summation blocks are independent. N is a round over all angles, not one total scalar term.',relation='Machin-like angle-addition family; different rational decompositions, not unrelated mechanisms.')
add('ARC-007','Madhava geometric arctangent','madhava',r'\pi=\sqrt{12}\sum_{n=0}^{\infty}\frac{(-1)^n}{3^n(2n+1)}','S06','Arctan(1/sqrt(3))=pi/6','N summands',r'\log_{10}3\ \mathrm{digits/term}')
add('ARC-008','Euler transformed Leibniz','euler',r'\pi=\sum_{n=0}^{\infty}\frac{2^{n+1}(n!)^2}{(2n+1)!}','S08','Equation 4','N summands',r'\log_{10}2\ \mathrm{digits/term}')
add('ARC-009','Euler–Machin combination','euler_machin',r'\pi=\sum_{n=0}^{\infty}\frac{2^{n+1}(n!)^2}{(2n+1)!}\left(\frac{20}{13^{n+1}}-\frac{239}{28561^{n+1}}\right)','S18,S06','Substitution of Machin arguments in Euler arctangent expansion','N paired summands',r'\log_{10}26\ \mathrm{digits/step}',status='derived combination; novelty unestablished',relation='Euler arctangent expansion applied to Machin, not an independent identity family.')
add('ARC-010','Half-angle reduced arctangent','halfangle',r'\pi=2^{m+2}\sum_{n=0}^{\infty}\frac{(-1)^na_m^{2n+1}}{2n+1},\qquad a_0=1,\quad a_{j+1}=\frac{a_j}{1+\sqrt{1+a_j^2}}','S10,S16','Standard argument reduction; m=1660 reproducible preset','N Taylor terms AFTER m radical steps',r'-2\log_{10}a_m\ \mathrm{digits/term}',{'depth':1660},error_latex=r'|e_{N,m}|\leq\frac{2^{m+2}a_m^{2N+1}}{2N+1}',parallelism='Preprocessing chain is sequential. Taylor summation can be split; setup must be counted.')
add('ARC-011','Arcsine at one half','arcsin',r'\pi=3\sum_{n=0}^{\infty}\frac{\binom{2n}{n}}{16^n(2n+1)}','S06','4.24.1 at z=1/2','N summands',r'\log_{10}4\ \mathrm{digits/term}')
add('ARC-012','Brink accelerated Nilakantha transform','brink',r'\pi=\sum_{n=0}^{\infty}\frac{(5n+3)n!(2n)!}{2^{n-1}(3n+2)!}','S08','Equation 3','N summands',r'\log_{10}(27/2)\ \mathrm{digits/term}')

ram=[
 ('1/2,1/2,1/2','1','6','1/4','4'),
 ('1/2,1/2,1/2','5','42','1/64','16'),
 ('1/2,1/2,1/2','5*sqrt(5)-1','42*sqrt(5)+30','((sqrt(5)-1)/2)**8/64','32'),
 ('1/2,1/3,2/3','2','15','2/27','27/4'),
 ('1/2,1/3,2/3','4','33','4/125','15*sqrt(3)/2'),
 ('1/2,1/6,5/6','1','11','4/125','5*sqrt(5)/(2*sqrt(3))'),
 ('1/2,1/6,5/6','8','133','(4/85)**3','85*sqrt(85)/(18*sqrt(3))'),
 ('1/2,1/4,3/4','3','20','-1/4','8'),
 ('1/2,1/4,3/4','3','28','-1/48','16/sqrt(3)'),
 ('1/2,1/4,3/4','23','260','-1/324','72'),
 ('1/2,1/4,3/4','41','644','-1/(5*72**2)','288/sqrt(5)'),
 ('1/2,1/4,3/4','1123','21460','-1/882**2','3528'),
 ('1/2,1/4,3/4','1','8','1/9','2*sqrt(3)'),
 ('1/2,1/4,3/4','1','10','1/81','9/(2*sqrt(2))'),
 ('1/2,1/4,3/4','3','40','1/2401','49/(3*sqrt(3))'),
 ('1/2,1/4,3/4','19','280','1/9801','198/sqrt(11)'),
 ('1/2,1/4,3/4','1103','26390','1/99**4','9801/(2*sqrt(2))')]

def expr_tex(x):
    # SymPy is only an authoring dependency, not a runtime dependency.
    import sympy as sp
    return sp.latex(sp.sympify(x))

for i,(rs,A,B,z,K) in enumerate(ram,1):
    p=dict(r=rs.split(','),A=A,B=B,z=z,K=K)
    par=r'\begin{gathered}\frac{1}{\pi}=\frac{1}{K}\sum_{n=0}^{\infty}\frac{(r_1)_n(r_2)_n(r_3)_n}{(n!)^3}(A+Bn)z^n,\\'
    par+=r'(r_1,r_2,r_3)=('+','.join(expr_tex(x) for x in p['r'])+r'),\quad (A,B)=('+expr_tex(A)+','+expr_tex(B)+r'),\\z='+expr_tex(z)+r',\quad K='+expr_tex(K)+r'.\end{gathered}'
    add(f'HYP-{i:03}',f'Ramanujan 1914 equation {i+27}'+(' (1103 series)' if i==17 else ''),'hyper',par,'S01',f'Equation {i+27}; normalized Pochhammer form','N summands before reciprocal',r'-\log_{10}|z|\ \mathrm{digits/term}',p,relation='One of seventeen explicit members in Ramanujan’s 1914 paper. Normalization is not counted as another formula.')

add('HYP-018','Chudnovsky','chudnovsky',r'\frac{1}{\pi}=12\sum_{n=0}^{\infty}\frac{(-1)^n(6n)!(13591409+545140134n)}{(3n)!(n!)^3\,640320^{3n+3/2}}','S03','Section 2.1','N summands before reciprocal',r'\log_{10}(640320^3/1728)\approx14.18164746',parallelism='Implemented serial recurrence, integer binary splitting, and process-parallel binary splitting. Same formula ID for all three backends.')
add('HYP-019','Borwein class-number-two (sqrt 61)','borwein25',r'\begin{gathered}\frac{1}{\pi}=12\sum_{n=0}^{\infty}\frac{(-1)^n(6n)!(A+Bn)}{(3n)!(n!)^3C^{n+1/2}},\\A=1657145277365+212175710912\sqrt{61},\\B=107578229802750+13773980892672\sqrt{61},\\C=\bigl(5280(236674+30303\sqrt{61})\bigr)^3.\end{gathered}','S11,S12','Class number two, discriminant -427','N summands before reciprocal',r'\log_{10}(C/1728)\approx24.95589966',parallelism='Blocks can be split; exact arithmetic lies in a quadratic field, unlike integer-only Chudnovsky splitting.')

level2_series=[
 ('2*sqrt(2*sqrt(2)+1)','3*(sqrt(2)-1)','8*(2*sqrt(2)-1)','2**8*(1+sqrt(2))**4*(1+2*sqrt(2))**2'),
 ('98*sqrt(3)','71-12*sqrt(2)','40*(19+3*sqrt(2))','48**2*(5+4*sqrt(2))**4'),
 ('18*sqrt(4*sqrt(2)+3)','31-10*sqrt(2)','56*(5+sqrt(2))','12**4*(1+sqrt(2))**8*(3+4*sqrt(2))**2'),
 ('162*sqrt(7)','136*sqrt(2)-25*sqrt(5)','40*(46*sqrt(2)+11*sqrt(5))','1008**2*(8*sqrt(2)+5*sqrt(5))**4'),
 ('882*sqrt(6*sqrt(2)+1)','106983-75037*sqrt(2)','40*(11133-7300*sqrt(2))','12**4*(1+sqrt(2))**20*(1+2*sqrt(2))**4*(1+6*sqrt(2))**2')]
for i,(K,A,B,D) in enumerate(level2_series,1):
    # Preserve factorization in executable parameters; displayed constants may be simplified algebraically.
    tex=r'\begin{gathered}\frac{1}{\pi}=\frac{1}{K}\sum_{n=0}^{\infty}\frac{(4n)!}{(n!)^4}\frac{A+Bn}{D^n},\\K='+expr_tex(K)+r',\quad A='+expr_tex(A)+r',\\B='+expr_tex(B)+r',\\D='+expr_tex(D)+r'.\end{gathered}'
    nu=[7,15,23,35,71][i-1]
    add(f'HYP-{20+i:03}',f'Ramanujan-type level 2, nu={nu}','factorial4',tex,'S24',f'Table 7; level 2; parameter nu={nu}','N summands before reciprocal',r'\log_{10}(D/256)\ \mathrm{digits/term}',dict(K=K,A=A,B=B,D=D),status='published tabulated identity; exact normalization and numerical checks',relation='Member of the level-2 hypergeometric family. Exact algebraic normalization is checked against the source table.')


add('DIG-001','Bailey–Borwein–Plouffe','bbp',r'\pi=\sum_{n=0}^{\infty}\frac{1}{16^n}\left(\frac{4}{8n+1}-\frac{2}{8n+4}-\frac{1}{8n+5}-\frac{1}{8n+6}\right)','S04','Equation 1','N complete four-fraction blocks',r'\log_{10}16\ \mathrm{digits/step}',parallelism='Blocks and hexadecimal digit requests can be independent. Decimal prefix summation and remote hex extraction are separate modes.')
add('DIG-002','Bellard binary-digit series','bellard',r'\begin{aligned}\pi=\frac{1}{64}\sum_{n=0}^{\infty}\frac{(-1)^n}{1024^n}\Bigl(&-\frac{32}{4n+1}-\frac{1}{4n+3}+\frac{256}{10n+1}\\&-\frac{64}{10n+3}-\frac{4}{10n+5}-\frac{4}{10n+7}+\frac{1}{10n+9}\Bigr).\end{aligned}','S05','Equation 1','N complete seven-fraction blocks',r'\log_{10}1024\ \mathrm{digits/step}')
add('DIG-003','Alternating base-four BBP-type series','base4',r'\pi=\sum_{n=0}^{\infty}\frac{(-1)^n}{4^n}\left(\frac{2}{4n+1}+\frac{2}{4n+2}+\frac{1}{4n+3}\right)','S05','Equation 5','N complete three-fraction blocks',r'\log_{10}4\ \mathrm{digits/step}')

add('ITR-001','Archimedes polygon iteration','archimedes',r'\begin{gathered}u_0=2\sqrt3,\quad l_0=3,\quad u_{k+1}=\frac{2u_kl_k}{u_k+l_k},\quad l_{k+1}=\sqrt{u_{k+1}l_k},\\\pi=\lim_{N\to\infty}\frac{u_N+l_N}{2},\qquad l_N<\pi<u_N.\end{gathered}','S02','Algorithm 68; midpoint chosen as reported approximation','N polygon doublings',r'|e_N|=\Theta(4^{-N})',parallelism='Iterations depend on preceding values.',error_latex=r'|e_N|\leq (u_N-l_N)/2')
add('ITR-002','Gauss–Legendre / Brent–Salamin','agm',r'\begin{gathered}a_0=1,\ b_0=1/\sqrt2,\ t_0=1/4,\ p_0=1,\\a_{k+1}=(a_k+b_k)/2,\quad b_{k+1}=\sqrt{a_kb_k},\\t_{k+1}=t_k-p_k(a_k-a_{k+1})^2,\quad p_{k+1}=2p_k,\\\pi=\lim_{N\to\infty}\frac{(a_N+b_N)^2}{4t_N}.\end{gathered}','S09','Gauss–Legendre quadratic algorithm','N AGM updates',r'd_{N+1}\sim 2d_N',parallelism='Iteration chain is sequential; high precision multiplications and roots can use a parallel arithmetic library.')
add('ITR-003','Borwein cubic','cubic',r'\begin{gathered}a_0=1/3,\quad s_0=(\sqrt3-1)/2,\\r_{k+1}=\frac{3}{1+2(1-s_k^3)^{1/3}},\quad s_{k+1}=(r_{k+1}-1)/2,\\a_{k+1}=r_{k+1}^2a_k-3^k(r_{k+1}^2-1),\quad\pi=\lim_{N\to\infty}a_N^{-1}.\end{gathered}','S02','Algorithm 70','N cubic updates',r'd_{N+1}\sim 3d_N',parallelism='Sequential updates; arithmetic-level parallelism is possible.')
add('ITR-004','Borwein quartic','quartic',r'\begin{gathered}a_0=6-4\sqrt2,\quad y_0=\sqrt2-1,\\y_{k+1}=\frac{1-(1-y_k^4)^{1/4}}{1+(1-y_k^4)^{1/4}},\\a_{k+1}=a_k(1+y_{k+1})^4-2^{2k+3}y_{k+1}(1+y_{k+1}+y_{k+1}^2),\\\pi=\lim_{N\to\infty}a_N^{-1}.\end{gathered}','S09,S02','Algorithm 71; equivalence proved by Brent','N quartic updates',r'd_{N+1}\sim4d_N',relation='One quartic update is equivalent to two Gauss–Legendre updates in exact arithmetic.',parallelism='Sequential updates; arithmetic-level parallelism is possible.')
add('CMP-001','Nested binomial–arctangent, fixed depth','nested',r'\begin{gathered}a_0=1,\ a_{j+1}=\frac{a_j}{1+\sqrt{1+a_j^2}},\quad b=a_{m-1},\\h_N(b)=\sum_{k=1}^N\frac{(-1)^{k-1}(2k)!b^{2k-1}}{4^k(k!)^2(2k-1)},\\\pi=\lim_{N\to\infty}2^{m+2}\sum_{n=0}^{N-1}\frac{(-1)^n h_N(b)^{2n+1}}{2n+1}.\end{gathered}','S18,S10','Fixed m=1660 diagonal truncation','N terms in BOTH sums, after m-1 radical steps',r'-2\log_{10}b\ \mathrm{digits/step}',{'depth':1660},status='derived combination; proof in report, novelty unestablished',parallelism='Sequential radical preprocessing; both polynomial evaluations can be split, but precision and setup cost dominate.')
add('CMP-002','Nested binomial–arctangent, growing depth','growing',r'\begin{gathered}f(x)=\frac{x}{1+\sqrt{1+x^2}},\quad L_N=N+c,\quad c=1658\ \text{by default},\\\pi=\lim_{N\to\infty}2^{N+c+3}\sum_{n=0}^{N-1}\frac{(-1)^n}{2n+1}\left[\sum_{k=1}^{N}\frac{(-1)^{k-1}(2k)!\bigl(f^{\circ L_N}(1)\bigr)^{2k-1}}{4^k(k!)^2(2k-1)}\right]^{2n+1}.\end{gathered}','S18,S10,S17','Diagonal truncation with a variable radical depth','N terms in each sum AND N+c radical steps; c is the offset parameter',r'd_N\geq (\log_{10}4)N(N+c)-O(1)',{'offset':1658},status='derived combination; proof in report, novelty unestablished',error_latex=r'|e_N|\leq\left(1+\frac{4^{1-N}}{2N+1}\right)4^{-N(N+c)}',relation='Variable-depth schedule of the nested family. Quadratic growth of digits in N is not quadratic iteration order.',parallelism='Radical chain is sequential; separately computing several N values can be parallelized.')
add('PAR-001','Saha–Sinha parametric expansion','saha',r'\begin{gathered}\pi=4+\sum_{n=1}^{\infty}\frac{1}{n!}\left(\frac{1}{n+\lambda}-\frac{4}{2n+1}\right)\left(\frac{(2n+1)^2}{4(n+\lambda)}-n\right)_{n-1},\\\lambda>0,\qquad (a)_j=\prod_{r=0}^{j-1}(a+r).\end{gathered}','S14,S15','Supplement section IV; parametric identity','N corrections after 4',r'\text{Parameter-dependent; measured rather than assigned a universal slope}',{'lambda':3},parallelism='Summands are independent, but naive rising products require quadratic total work.')
add('INT-001','Arctangent integral, Simpson evaluation','integral_atan',r'\pi=4\int_0^1\frac{dx}{1+x^2}','S06','Fundamental theorem of calculus','N Simpson panels (2N subintervals)',r'|e_N|=O(N^{-4})\ \text{(bound, not necessarily sharp)}',parallelism='Quadrature samples are independent; parallel reduction is straightforward.')
add('INT-002','Quarter-circle area, midpoint evaluation','integral_circle',r'\pi=4\int_0^1\sqrt{1-x^2}\,dx','S06','Circle area; direct substitution x=sin(t)','N midpoint subintervals',r'|e_N|=\Theta(N^{-3/2})',parallelism='Quadrature samples are independent.')
add('INT-003','Gaussian integral, transformed midpoint evaluation','integral_gaussian',r'\pi=4\left[\int_0^1\frac{\exp\!\left(-\left(\frac{t}{1-t}\right)^2\right)}{(1-t)^2}\,dt\right]^2','S20','Gaussian integral with x=t/(1-t)','N midpoint subintervals',r'|e_N|=O(N^{-2})',parallelism='Quadrature samples are independent; transcendental function costs are included.')

add('HYP-020','Guillera inverse-square series','guillera',r'\frac{128}{\pi^2}=\sum_{n=0}^{\infty}\frac{(-1)^n\binom{2n}{n}^{5}(820n^2+180n+13)}{2^{20n}}','S22','Section 3, last k=0 identity','N summands, then positive square root of the reciprocal',r'\log_{10}1024\ \mathrm{digits/term}',relation='A series for 1/pi squared; the positive square root recovers pi.')
add('ARC-013','Half-angle reduced arcsine','halfangle_asin',r'\begin{gathered}s_0=1/\sqrt2,\quad s_{j+1}=\frac{s_j}{\sqrt{2(1+\sqrt{1-s_j^2})}},\\\pi=2^{m+2}\sum_{n=0}^{\infty}\frac{\binom{2n}{n}s_m^{2n+1}}{4^n(2n+1)}.\end{gathered}','S17,S06','Half-angle arcsine series; stable rationalized recurrence; index shifted so m=0 is pi/4','N arcsine terms AFTER m radical steps',r'-2\log_{10}s_m\ \mathrm{digits/term}',{'depth':16},relation='Half-angle family related to ARC-010; a sine coefficient and arcsine series replace tangent and arctangent.',parallelism='Sequential radical setup; series blocks can be summed independently.')

# Exact normalized members admitted after a complete audit of Tables 5–11.
for item in json.loads((ROOT/'modular_additions.json').read_text()):
    p=item['params']
    tex=r'\begin{gathered}\frac1\pi=\frac1K\sum_{n=0}^{\infty}\frac{(r_1)_n(r_2)_n(r_3)_n}{(n!)^3}(A+n)z^n,\\'
    tex+=r'(r_1,r_2,r_3)=('+','.join(expr_tex(x) for x in p['r'])+r'),\\ A='+expr_tex(p['A'])+r',\\z='+expr_tex(p['z'])+r',\\K='+expr_tex(p['K'])+r'.\end{gathered}'
    is_bauer=item['asymptotic_digits_per_step']==0
    add(item['id'][3:],'Bauer alternating binomial series (1859)' if is_bauer else item['name'],'hyper',tex,'S24',f"Table {item['table']}; parameter nu={item['nu']}; Theorem 2.4",'N summands before reciprocal',r'|e_N|=\Theta(N^{-1/2})' if is_bauer else r'-\log_{10}|z|\ \mathrm{digits/term}',p,relation='An admitted level-1–4 modular-table member. Exact normalized duplicates share one ID; family members are not independent mechanisms.')
from extra_catalogue import extend
extend(add,SOURCES)

SOURCES['S33']=['Paul Zimmermann, What if Gauss had had a computer?',
                'https://members.loria.fr/PZimmermann/talks/gauss.pdf',
                'Slides 12 and 17 give the three angle identities.']
for code,name,angles,slide in [
    ('ARC-016','Gauss three-angle',[(48,18),(32,57),(-20,239)],12),
    ('ARC-017','Gauss four-angle',[(48,38),(80,57),(28,239),(96,268)],12),
    ('ARC-018','Størmer three-angle',[(24,8),(8,57),(4,239)],17),
]:
    terms=''.join(('+' if c>0 and j else '')+str(c)+r'\arctan(1/'+str(q)+')'
                  for j,(c,q) in enumerate(angles))
    add(code,name,'machin',r'\pi='+terms,'S33,S06',f'Zimmermann, slide {slide}',
        'N Taylor terms per angle',r'2\log_{10}(\min_j q_j)\ \mathrm{digits/step}',
        {'angles':angles},relation='A distinct rational angle decomposition in the Machin family.')

entries.sort(key=lambda e:e['id'])
for e in entries:
    if e['id']=='PI-CLS-007':
        e['sources']=['S23'];e['relation']='These finite continued-fraction approximants equal Leibniz sums with N+1 terms. Different notation and execution, same approximants.'
    if e['id']=='PI-HYP-019':e['sources']=['S11','S24']
# Numerical asymptotic rates describe the default parameters, not wall-clock speed.
import math
import sympy as sp
for e in entries:
    k=e['kind'];p=e['params'];rate=None
    val=lambda x:float(sp.N(sp.sympify(x),18))
    if k=='hyper':rate=-math.log10(abs(val(p['z'])))
    elif k=='factorial4':rate=math.log10(val(p['D'])/256)
    elif k=='machin':rate=2*math.log10(min(q for c,q in p['angles']))
    elif k in ['viete','archimedes','arcsin','base4']:rate=math.log10(4)
    elif k=='madhava':rate=math.log10(3)
    elif k=='euler':rate=math.log10(2)
    elif k=='euler_machin':rate=math.log10(26)
    elif k=='brink':rate=math.log10(27/2)
    elif k=='chudnovsky':rate=math.log10(640320**3/1728)
    elif k=='borwein25':rate=math.log10(val('(5280*(236674+30303*sqrt(61)))**3')/1728)
    elif k=='bbp':rate=math.log10(16)
    elif k in ['bellard','guillera']:rate=math.log10(1024)
    elif k in ['halfangle','nested','halfangle_asin']:
        m=p['depth']-(1 if k=='nested' else 0)
        if m>100:rate=2*(m+2)*math.log10(2)-2*math.log10(math.pi)
        else:
            angle=math.pi/2**(m+2)
            rate=-2*math.log10(math.sin(angle) if k=='halfangle_asin' else math.tan(angle))
    if rate is not None:e['asymptotic_digits_per_step']=rate
data={'version':'2.0','research_date':'2026-12-05','scope':'Curated, finite inventory, not an exhaustive list of all pi identities. Parameter presets and execution backends are not extra formula IDs.','sources':{k:dict(title=v[0],url=v[1],note=v[2]) for k,v in SOURCES.items()},'entries':entries}
(ROOT/'catalogue.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
print(f'Wrote {len(entries)} executable catalogue entries.')
