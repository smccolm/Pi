"""Additional approximation sequences, using the same catalogue schema."""
import math
import sympy as sp

def extend(add, sources):
    sources['S18']=['Elementary constructions and derivations in this report','','Euler arctangent transformation, rationalized half-angle reduction and diagonal truncation. No historical novelty claim.']
    sources['S25']=['Krishnachandran, On Madhava and his correction terms for the Madhava-Leibniz series for pi (2024)','https://arxiv.org/html/2405.11134v1','Sections 3–8; original Kerala verses, translations, rationales and continued-fraction extensions.']
    sources['S26']=['Borwein and Garvan, Approximations to pi via the Dedekind eta function (1996)','https://qseries.org/fgarvan/papers/approx-to-pi.pdf','Section 8, nonic iteration; higher-order modular iterations.']
    sources['S27']=['Sun, New series for powers of pi and related congruences (2020)','https://aimspress.com/article/doi/10.3934/era.2020070?viewType=HTML','Electronic Research Archive 28, 1273–1342. The three proved examples in the abstract are implemented; conjectures are not admitted as proved identities.']
    sources['S28']=['Sun, New type series for powers of pi (2021; accepted version 2022)','https://arxiv.org/abs/2110.03651v8','The two proved examples in the abstract; conjectural sections require separate review.']
    sources['S29']=['Sun, Some new series for 1/pi motivated by congruences (2023)','https://doi.org/10.4064/cm9017-2-2023','Colloquium Mathematicum 173, 89–109. Proved W-polynomial example in the abstract.']
    sources['S30']=['Euler, De summis serierum reciprocarum (written 1735; published 1740)','https://scholarlycommons.pacific.edu/euler-works/41/','Primary Latin text and translation; historical coverage of reciprocal-power sums. No new ID for a translated identity.']
    sources['S31']=['Liu Hui, commentary on circle division in The Nine Chapters (third century), Chinese transcription','https://zh.wikisource.org/zh-hans/劉徽割圓術','Primary-text transcription, not a manuscript-critical edition. Geometric doubling belongs to the polygon family already represented; historical precision claims are not inferred from modern notation.']
    sources['S32']=['UNISCIEL, Series numeriques: Calcul, exact ou approche, de la somme d une serie','https://uel.unisciel.fr/mathematiques/serie/serie_ch01/co/apprendre_20.html','French course, Example 2; binomial expansion integrated over a quarter circle. Historical priority is not asserted.']
    add('CLS-008','Arctangent continued fraction','atan_cf',r'\pi=\frac{4}{1+\cfrac{1^2}{3+\cfrac{2^2}{5+\cfrac{3^2}{7+\cdots}}}}','S19','DLMF 4.25.4 at z=1','N square numerators, followed by the reciprocal',r'\text{Geometric; measured finite convergents}',parallelism='Backward recurrence is sequential; continuant matrix products permit a tree reduction.',relation='Inverse-tangent continued fraction; differs from the odd-square Brouncker convergents.')
    add('CLS-009','Arcsine continued fraction','asin_cf',r'\pi=\frac{3\sqrt3/2}{1-\cfrac{1\cdot2/4}{3-\cfrac{1\cdot2/4}{5-\cfrac{3\cdot4/4}{7-\cfrac{3\cdot4/4}{9-\cdots}}}}}','S19','DLMF 4.25.3 at z=1/2','N fraction numerators, following the displayed repeated-pair pattern',r'\text{Geometric; measured finite convergents}',parallelism='Backward recurrence is sequential; continuant matrix products permit a tree reduction.')
    n=sp.Symbol('n',integer=True,nonnegative=True)
    def binrow(code,name,factors,q,poly,offset,scale,start=0,power=1,den=None,source='S02',locator='',relation=None):
        den=den or []
        term=sp.sympify(q)**n*sum(sp.sympify(c)*n**i for i,c in enumerate(poly))
        for a,b,p in factors:term*=sp.factorial(a*n+b)**p
        for a,b,p in den:term/=(a*n+b)**p
        # Keep the infinite sum inert. Asking a symbolic evaluator for signs of
        # fractional powers of a Sum can trigger an unintended infinite-sum eval.
        expression=r'\left['+sp.latex(sp.sympify(offset))+r'+\left('+sp.latex(sp.sympify(scale))+r'\right)\sum_{n='+str(start)+r'}^{\infty}'+sp.latex(term)+r'\right]'
        if str(power)!='1':expression+='^{'+sp.latex(sp.Rational(str(power)))+'}'
        rate_ratio=abs(float(sp.N(sp.sympify(q))))
        balance=sum(a*p for a,b,p in factors)
        if balance==0:
            for a,b,p in factors:rate_ratio*=a**(a*p)
        gain=max(0,-math.log10(rate_ratio)) if balance==0 else None
        extra={'relation':relation or 'A distinct finite approximation sequence within the binomial/factorial family; transformations can relate these identities.'}
        if gain is not None:extra['asymptotic_digits_per_step']=gain
        add(code,name,'factorial_sum',r'\pi='+expression,source,locator,'N summands, beginning at n='+str(start)+', followed by the displayed transformation',r'-\log_{10}|q|\ \text{digits/term, where }q\text{ is the limiting term ratio}' if gain else r'\text{Algebraic decay; see measured profile}',dict(factors=factors,q=str(q),poly=list(map(str,poly)),offset=str(offset),scale=str(scale),start=start,power=str(power),den=den),**extra)
    central=[[2,0,1],[1,0,-2]]
    inv=lambda a,b:[[a,0,-1],[b,0,1],[a-b,0,1]]
    F=[[2,0,2],[3,0,1],[6,0,-1],[1,0,-1]]
    rows=[
      (19,inv(4,2),'4',[0,12],'-8/3','1/3',0),
      (20,central,'1/4',[1],'12*log(2)**2','6',1,'1/2',[[1,0,2]]),
      (21,inv(6,3),'8',[8,-24,126],'-52/15','1/15',0),
      (22,inv(8,4),'16',[-16,424,-928,1920],'-304/105','1/105',0),
      (23,inv(3,1),'8/3',[1,49],'-81/(16*sqrt(3))','1/(16*sqrt(3))',0),
      (24,inv(3,1),'8/3',[338,-245],'(162-18*log(3))/(6*sqrt(3))','-1/(6*sqrt(3))',0),
      (25,inv(3,1),'1/2',[-6,50],'0','1',0),
      (26,F,'-4',[201,-952],'-42/15','1/15',1),
      (27,F,'8',[-17,350],'-27/(15*sqrt(2))','1/(15*sqrt(2))',0),
      (28,F,'-27',[81,-1080],'-243/(40*sqrt(3))','1/(40*sqrt(3))',1),
      (29,F,'-1/3',[4123,-22100],'-89/(20*sqrt(3))','1/(20*sqrt(3))',1),
      (30,inv(5,2),'-1/2',[3028,482,-77362,89012],'(528-240*log(2))/15','1/15',1),
      (31,inv(4,1),'9',[-12724,-130971,2743],'24516/(360*sqrt(3))','-1/(360*sqrt(3))',1),
      (32,inv(4,1),'8',[-520,-6240,430],'-1164/45','1/45',1),
      (33,inv(4,1),'3',[480,-15215,7175],'-1872/(40*sqrt(3))','1/(40*sqrt(3))',1),
      (34,inv(4,1),'9/8',[5692,6335,-5415],'(576*log(2)-324)/(288*sqrt(3))','1/(288*sqrt(3))',0),
      (35,inv(4,1),'9/8',[7517,1145,18050],'(576*log(2)-7587)/(1008*sqrt(3))','1/(1008*sqrt(3))',0),
      (49,inv(2,1),'2',[2],'-4','1',0)]
    for j,row in enumerate(rows,1):
        if j in [16,17]:continue # Unresolved source expressions; see coverage audit.
        loc,*args=row
        binrow(f'BIN-{j:03}',f'Binomial series, Bailey formula {loc}',*args,locator=f'Formula {loc}; credits section identifies its derivation trail')
    binrow('ARC-014','Newton integrated binomial series',central,'1/16',[1],'3*sqrt(3)/4','-6',den=[[2,3,1],[2,-1,1]],locator='Formula 9')
    binrow('ARC-015','Integrated quarter-circle binomial series',central,'1/4',[1],'4','-4',start=1,den=[[2,-1,1],[2,1,1]],source='S32',locator='Example 2; integrate the binomial expansion of sqrt(1-x squared)',relation='Termwise integration of the circle-area identity. Different approximants from numerical quadrature of the same integral.')
    binrow('BIN-019','Guillera positive inverse-square series',[[4,0,1],[2,0,2],[1,0,-8]],'1/65536',[3,34,120],'0','1/32',power='-1/2',source='S22,S02',locator='Guillera section 3; Bailey formula 45')
    binrow('BIN-020','Sun 2020 inverse-central-binomial square series',[[2,0,-3],[1,0,6]],'16',[1,3],'8','2',start=1,power='1/2',den=[[2,1,2],[1,0,3]],source='S27',locator='Abstract, second proved example')
    binrow('BIN-021','Sun 2022 polynomial-weight inverse-pi series',[[2,0,3],[1,0,-6]],'1/4096',[0,0,0,210,-425,198],'0','-21',start=1,power='-1',source='S28',locator='Abstract, first proved example; zero n=0 term omitted')
    binrow('BIN-022','Sun 2022 inverse-binomial square series',[[2,0,-3],[1,0,6]],'1',[47,-227,198],'816','-63/4',power='1/2',source='S28',locator='Abstract, second proved example')
    binrow('BIN-023','Sun 2020 rational-weight Chudnovsky transform',[[6,0,1],[3,0,-1],[1,0,-3]],'-1/640320**3',[19850391655004126179,657229991696087780968,637379600041024803108],'0','5/(18*557403**3*sqrt(10005))',power='-1',den=[[1,1,1],[2,-1,1],[6,-1,1]],source='S27',locator='Abstract, first proved example',relation='Rational-polynomial weighting of the Chudnovsky coefficient. Same asymptotic ratio, different finite approximants.')
    for j in range(1,6):
        base=r'4N'
        cf=base
        for k in range(j-1,0,-1):cf=base+r'+\frac{'+str(4*k*k)+'}{'+cf+'}'
        tex=r'\begin{gathered}\pi=\lim_{N\to\infty}4\left[\sum_{n=0}^{N-1}\frac{(-1)^n}{2n+1}+(-1)^N R(N)\right],\\R(N)=\frac{1}{'+cf+r'}.\end{gathered}'
        add(f'ACC-{j:03}',('Madhava correction ' if j<=3 else 'Continued-fraction correction ')+str(j),'madhava_correction',tex,'S25',f'Sections 4 and 7.3; correction convergent {j}','N Leibniz summands plus one fixed rational correction',rf'|e_N|=\Theta(N^{{-{2*j+1}}})',dict(order=j),relation='Shares the Leibniz partial sum; a different rational tail correction defines each approximation sequence. The last two are extensions, not attributed to Madhava.')
    add('ITR-005','Borwein nonic iteration','nonic',r'\begin{gathered}a_0=1/3,\ r_0=(\sqrt3-1)/2,\ s_0=(1-r_0^3)^{1/3},\\t_k=1+2r_k,\quad u_k=(9r_k(1+r_k+r_k^2))^{1/3},\\v_k=t_k^2+t_ku_k+u_k^2,\quad w_k=27(1+s_k+s_k^2)/v_k,\\a_{k+1}=w_ka_k+3^{2k-1}(1-w_k),\\s_{k+1}=\frac{(1-r_k)^3}{(t_k+2u_k)v_k},\quad r_{k+1}=(1-s_{k+1}^3)^{1/3},\\\pi=\lim_{N\to\infty}a_N^{-1}.\end{gathered}','S26,S02','Borwein–Garvan section 8; Bailey algorithm 72','N complete nonic updates',r'd_{N+1}\sim9d_N',parallelism='Sequential update chain; large multiplications and roots may use parallel arithmetic.')
    add('SAT-001','Sato-type binomial convolution at level 7','sato7',r'\begin{gathered}\pi=\frac{22^3}{\sqrt7\displaystyle\sum_{n=0}^{\infty}T_n(11895n+1286)(-22^{-3})^n},\\T_n=\sum_{j=0}^n\binom nj^2\binom{2j}n\binom{n+j}j.\end{gathered}','S24','Abstract; level-7 series, parameter 61','N outer summands; each coefficient includes a finite binomial sum',r'\text{Geometric; coefficient generation is included in time}',parallelism='Inner coefficient sums and outer blocks can be independent.',relation='Higher-level binomial coefficient sequence; hypergeometric transformations relate this to level-1 series, so it is not an unrelated mechanism.')
    add('SAT-002','Sun central-trinomial convolution','trinomial',r'\begin{gathered}\pi=\frac{25}{8\displaystyle\sum_{n=0}^{\infty}(3n+1)(-100)^{-n}\sum_{k=0}^n\binom nk^2T_kT_{n-k}},\\T_k=\sum_{j=0}^{\lfloor k/2\rfloor}\binom{k}{2j}\binom{2j}j25^j.\end{gathered}','S27','Abstract, third proved example','N outer summands, including coefficient generation',r'\text{Geometric; measured with the finite convolution cost}',parallelism='Convolution terms are independent after coefficient preparation.')
    add('SAT-003','Sun W-polynomial series','sun_w',r'\begin{gathered}\pi=\frac{147758475}{\sqrt{95}\displaystyle\sum_{n=0}^{\infty}\frac{41673840n+4777111}{5780^n}W_n(1444/1445)},\\W_n(x)=\sum_{k=0}^n\binom nk\binom{n+k}k\binom{2k}k\binom{2n-2k}{n-k}x^k.\end{gathered}','S29','Abstract, proved W-polynomial example','N outer summands, including polynomial evaluation',r'\text{Geometric; measured with polynomial evaluation included}',parallelism='Polynomial terms and outer summands can be split across workers.')
    add('INT-004','Dalzell rational integral','integral_dalzell',r'\pi=\frac{22}{7}-\int_0^1\frac{x^4(1-x)^4}{1+x^2}\,dx','S02','Formula 55','N Simpson panels (2N subintervals)',r'|e_N|=O(N^{-4})\ \text{(not asserted sharp)}',parallelism='Independent quadrature samples and reduction.')
    add('INT-005','Logarithmic integral','integral_log',r'\pi=2\log2+2\int_0^1\frac{\log(1+x^2)}{x^2}\,dx','S02','Formula 62; integrand at zero defined by continuity','N Simpson panels (2N subintervals)',r'|e_N|=O(N^{-4})',parallelism='Independent quadrature samples and reduction.')
    for j,q,block,scale,power,loc in [
        (4,'1/64',[[16,6,1,2],[-24,6,2,2],[-8,6,3,2],[-6,6,4,2],[1,6,5,2]],'9/8','1/2',16),
        (5,'1/729',[[81,12,1,1],[-54,12,2,1],[-9,12,4,1],[-12,12,6,1],[-3,12,7,1],[-2,12,8,1],[-1,12,10,1]],'1/(9*sqrt(3))','1',17),
        (6,'1/729',[[243,12,1,2],[-405,12,2,2],[-81,12,4,2],[-27,12,5,2],[-72,12,6,2],[-9,12,7,2],[-9,12,8,2],[-5,12,10,2],[1,12,11,2]],'2/27','1/2',18)]:
        bracket='+'.join(r'\frac{'+str(c)+r'}{('+str(a)+'n+'+str(b)+')^{'+str(p)+'}}' for c,a,b,p in block)
        tex=r'\pi=\left['+sp.latex(sp.sympify(scale))+r'\sum_{n=0}^{\infty}\left('+sp.latex(sp.sympify(q))+r'\right)^n\left('+bracket+r'\right)\right]^{'+sp.latex(sp.Rational(power))+'}'
        add(f'DIG-{j:03}',f'BBP-type block series, Bailey formula {loc}','rational_blocks',tex,'S02',f'Formula {loc}','N complete rational blocks, followed by the displayed root',r'-\log_{10}|q|\ \mathrm{digits/block}',dict(q=q,block=block,scale=scale,power=power),asymptotic_digits_per_step=-math.log10(float(sp.sympify(q))),relation='Digit-oriented rational blocks. This implementation computes a decimal prefix; remote extraction is implemented only for PI-DIG-001.')
