"""Produce a source-by-source coverage ledger, including unadmitted material."""
import json
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parent
data=json.loads((ROOT/'catalogue.json').read_text())
mapping={1:'CLS-001',2:'ARC-001',3:'ARC-002',4:'ARC-003',5:'ARC-004',6:'ARC-005',7:'ARC-006',8:'ARC-007',9:'ARC-014',10:'CLS-005',11:'HYP-017',12:'HYP-018',13:'DIG-001',14:'DIG-002',15:'DIG-003',16:'DIG-004',17:'DIG-005',18:'DIG-006',36:'HYP-002',37:'HYP-008',38:'HYP-010',39:'HYP-012',40:'HYP-013',41:'HYP-014',42:'HYP-009',43:'HYP-011',44:'HYP-015',45:'BIN-019',46:'HYP-020',47:'HYP-141',48:'HYP-001',49:'BIN-018',51:'INT-001',52:'INT-002',55:'INT-004',62:'INT-005',63:'INT-003',68:'ITR-001',69:'ITR-002',70:'ITR-003',71:'ITR-004',72:'ITR-005'}
for j in range(19,34):mapping[j]=f'BIN-{j-18:03}'
rows=[]
for n in range(1,73):
    r=dict(source='S02',formula_number=n)
    if n in mapping:
        r.update(status='represented',catalogue_id='PI-'+mapping[n])
        if n==14:r.update(status='related regrouping',note='The implemented Bellard grouping has different finite block boundaries. This printed regrouping is not counted as a separate entry.')
        if n==63:r.update(status='equivalent integral',note='Substitution x=u squared reduces this gamma integral to the Gaussian integral already implemented.')
    elif n in [34,35]:r.update(status='quarantined: printed lower index fails',note='Both the author PDF and journal HTML print n=0. Exact rational tail bounds prove the resulting putative value of pi exceeds 4; see audit_source_expressions.py. Starting at n=1 removes exactly the constant term and agrees numerically; this potential repair is not silently substituted for the source.',candidate_repair='n=1 instead of n=0',missing_constant=5692 if n==34 else 7517)
    elif n==50:r.update(status='queued: proof-status review',note='Almkvist–Guillera inverse-square series. Author lecture material labels related formulas conjectural. A current proof and exact normalization have not been established in this audit; no assertion that it remains unproved today.')
    elif n in [59,60]:r.update(status='queued: pi-free computational formulation',note='Printed integration limit is pi/2; a pi-free transformation and explicit approximation sequence are required before admission.')
    else:r.update(status='queued: quadrature implementation',note='Located integral identity. Endpoint treatment, extraction of pi and numerical rule have not yet been implemented and verified.')
    rows.append(r)
search=[
 dict(language='English',route='Author papers, journals, arXiv and DLMF; references followed backward and forward',result='Implemented modular, binomial, correction, iteration and convolution records; exact locators are in the catalogue.'),
 dict(language='Latin',route='Euler archive, De summis serierum reciprocarum, E41',url='https://scholarlycommons.pacific.edu/euler-works/41/',result='Historical source trail for the reciprocal-power family. A translation is not an additional identity.'),
 dict(language='Chinese',query='圆周率 刘徽 割圆术 祖冲之 迭代 公式',url='https://zh.wikisource.org/zh-hans/劉徽割圓術',result='Read a primary-text transcription of Liu Hui circle division. Its polygon-doubling mechanism is related to the existing polygon family; no claim that all historical algorithms are identical. Chinese searches also led to Sun papers, which are written in English.'),
 dict(language='French',route='UNISCIEL course, numerical series, Example 2',url='https://uel.unisciel.fr/mathematiques/serie/serie_ch01/co/apprendre_20.html',result='Integrated binomial series admitted as PI-ARC-015; equivalent geometric identities are cross-related.'),
 dict(language='Japanese',route='National Diet Library, Edo mathematics, pi column',url='https://www.ndl.go.jp/math/s1/c4.html',result='Historical discovery trail for wasan and polygon/radical methods. Primary wasan manuscripts remain unexamined; no extra entry is credited from this secondary exhibit.'),
 dict(language='German',query='Kreiszahl Lambert Kettenbruch arctan Euler Original',result='Continued-fraction leads. Implementations are grounded in the explicit NIST equations, not the search summaries.'),
 dict(language='Russian',query='формулы числа пи быстро сходящиеся ряды Борвейн',result='Discovery search did not establish an additional primary-source identity in this pass; no claimed coverage of the Russian corpus.'),
 dict(language='Persian',query='کاشانی رساله محیطیه',result='Historical leads for al-Kashi. Original Arabic/Persian manuscripts and their exact sequences remain in the research queue; no executable entry claimed from these search results.'),
 dict(language='Sanskrit and Malayalam tradition, through an English study',route='Krishnachandran 2024, verses, translations and rationales',url='https://arxiv.org/html/2405.11134v1',result='Three Madhava corrections and two explicitly later extensions implemented. This is not a claim of an independent philological reading of the manuscripts.')]
queue=[
 dict(id='RQ-001',source='S24',scope='Tables 12–54, higher modular levels; Table 55 coefficient constructions',work='Generate and validate the appropriate coefficient sequences, not the level-1–4 Pochhammer coefficients. One level-7 example is implemented; the remainder are not counted.'),
 dict(id='RQ-002',source='S27,S28,S29',scope='Full Sun theorem lists and separate conjecture lists',work='The six implemented proved examples are a starting subset. Audit theorem numbers, transformations and current proof status before admitting further members.'),
 dict(id='RQ-003',source='S26',scope='Quintic, septic and other higher-order algorithms',work='Verify pi-free initial values, branches, cancellation and step equivalences. Do not inflate counts by grouping repeated updates.'),
 dict(id='RQ-004',source='S02',scope='Remaining quadrature and inverse-square candidates',work='The 72-row coverage ledger names each missing implementation or unresolved expression.'),
 dict(id='RQ-005',source='historical primary manuscripts',scope='Wasan, Arabic/Persian, and additional Chinese and Indian texts',work='Trace exact recurrences and translations, separate approximations from convergent methods, and compare the finite approximation sequences.'),
 dict(id='RQ-006',source='S03,S09',scope='Computer backends and parallel crossover',work='Quadratic-field splitting, persistent workers, optimized multiplication, adaptive precision and memory measurement. New backends keep the identity ID.')]
obj=dict(research_date='2026-12-05',catalogue_count=len(data['entries']),bailey_72=rows,bailey_status_counts=dict(Counter(r['status'] for r in rows)),language_routes=search,research_queue=queue,scope='This is a completed, reproducible expansion pass over named sources, not an exhaustive inventory across all languages or time.')
(ROOT/'results'/'search_coverage.json').write_text(json.dumps(obj,ensure_ascii=False,indent=2))
out=['# Pi Atlas research and coverage record','','Research date: 5 December 2026.','',f"The catalogue contains {len(data['entries'])} executable approximation sequences. Counts include related family members, not that many unrelated mechanisms. Source discovery, mathematical identity and historical priority are separate fields.",'','## Completed source passes','','- Ramanujan 1914: all 17 displayed series, equations 28–44.','- Campbell, Cooper and Ye: every row of Tables 5–11 audited, with exact normalization and duplicate merging. Divergent and undefined rows are recorded, not admitted.','- Bailey: all 72 numbered items classified in `results/search_coverage.json`, including existing equivalents, implemented additions and specific remaining gaps.','- Sun: six proved examples implemented from three papers. Conjectural series are kept separate from proved identities.','- Madhava corrections: three historical corrections and two later continued-fraction extensions.','- Added Newton, inverse-binomial, continued-fraction, rational-block and nonic methods.','','## Transcription and numerical controls','','The HTML of S24, Table 6, parameter 13, renders the radical incorrectly. The original PDF, page 44, clearly gives sqrt(13); that PDF reading is used, with the original HTML expression retained in the audit.','',"Bailey formulas 34 and 35 fail with their printed lower index n=0. Exact rational tail certificates show their putative pi values exceed 11 and 6, respectively. Their proposed n=1 repairs are recorded but not admitted without a completed derivation or corrected source. The numerical discrepancy equals the included constant term. Formula 50 needs a separate proof-status review.",'','## Search routes','']
for r in search:
 out+=['### '+r['language'],'',r.get('query',r.get('route','')),'',r['result'],'']
 if r.get('url'):out +=[r['url'],'']
out+=['## Remaining research queue','']
for r in queue:out +=['- '+r['id']+': '+r['scope']+'. '+r['work']]
out+=['','## Measurement record','','Existing measurements retain their original research date. New entries have fresh step profiles and target runs; the data distinguish computation, verification and total target-search time. A finite-value accuracy check is not a proof of an infinite identity.','', 'No claim of historical originality or completeness follows from catalogue membership.']
(ROOT/'docs'/'RESEARCH_LOG.md').write_text('\n'.join(out)+'\n')
print(obj['catalogue_count'],obj['bailey_status_counts'])
