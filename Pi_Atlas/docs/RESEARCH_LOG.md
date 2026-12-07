# Pi Atlas research and coverage record

Research date: 5 December 2026.

The catalogue contains 226 executable approximation sequences. Counts include related family members, not that many unrelated mechanisms. Source discovery, mathematical identity and historical priority are separate fields.

## Completed source passes

- Ramanujan 1914: all 17 displayed series, equations 28–44.
- Campbell, Cooper and Ye: every row of Tables 5–11 audited, with exact normalization and duplicate merging. Divergent and undefined rows are recorded, not admitted.
- Bailey: all 72 numbered items classified in `results/search_coverage.json`, including existing equivalents, implemented additions and specific remaining gaps.
- Sun: six proved examples implemented from three papers. Conjectural series are kept separate from proved identities.
- Madhava corrections: three historical corrections and two later continued-fraction extensions.
- Added Newton, inverse-binomial, continued-fraction, rational-block and nonic methods.

## Transcription and numerical controls

The HTML of S24, Table 6, parameter 13, renders the radical incorrectly. The original PDF, page 44, clearly gives sqrt(13); that PDF reading is used, with the original HTML expression retained in the audit.

Bailey formulas 34 and 35 fail with their printed lower index n=0. Exact rational tail certificates show their putative pi values exceed 11 and 6, respectively. Their proposed n=1 repairs are recorded but not admitted without a completed derivation or corrected source. The numerical discrepancy equals the included constant term. Formula 50 needs a separate proof-status review.

## Search routes

### English

Author papers, journals, arXiv and DLMF; references followed backward and forward

Implemented modular, binomial, correction, iteration and convolution records; exact locators are in the catalogue.

### Latin

Euler archive, De summis serierum reciprocarum, E41

Historical source trail for the reciprocal-power family. A translation is not an additional identity.

https://scholarlycommons.pacific.edu/euler-works/41/

### Chinese

圆周率 刘徽 割圆术 祖冲之 迭代 公式

Read a primary-text transcription of Liu Hui circle division. Its polygon-doubling mechanism is related to the existing polygon family; no claim that all historical algorithms are identical. Chinese searches also led to Sun papers, which are written in English.

https://zh.wikisource.org/zh-hans/劉徽割圓術

### French

UNISCIEL course, numerical series, Example 2

Integrated binomial series admitted as PI-ARC-015; equivalent geometric identities are cross-related.

https://uel.unisciel.fr/mathematiques/serie/serie_ch01/co/apprendre_20.html

### Japanese

National Diet Library, Edo mathematics, pi column

Historical discovery trail for wasan and polygon/radical methods. Primary wasan manuscripts remain unexamined; no extra entry is credited from this secondary exhibit.

https://www.ndl.go.jp/math/s1/c4.html

### German

Kreiszahl Lambert Kettenbruch arctan Euler Original

Continued-fraction leads. Implementations are grounded in the explicit NIST equations, not the search summaries.

### Russian

формулы числа пи быстро сходящиеся ряды Борвейн

Discovery search did not establish an additional primary-source identity in this pass; no claimed coverage of the Russian corpus.

### Persian

کاشانی رساله محیطیه

Historical leads for al-Kashi. Original Arabic/Persian manuscripts and their exact sequences remain in the research queue; no executable entry claimed from these search results.

### Sanskrit and Malayalam tradition, through an English study

Krishnachandran 2024, verses, translations and rationales

Three Madhava corrections and two explicitly later extensions implemented. This is not a claim of an independent philological reading of the manuscripts.

https://arxiv.org/html/2405.11134v1

## Remaining research queue

- RQ-001: Tables 12–54, higher modular levels; Table 55 coefficient constructions. Generate and validate the appropriate coefficient sequences, not the level-1–4 Pochhammer coefficients. One level-7 example is implemented; the remainder are not counted.
- RQ-002: Full Sun theorem lists and separate conjecture lists. The six implemented proved examples are a starting subset. Audit theorem numbers, transformations and current proof status before admitting further members.
- RQ-003: Quintic, septic and other higher-order algorithms. Verify pi-free initial values, branches, cancellation and step equivalences. Do not inflate counts by grouping repeated updates.
- RQ-004: Remaining quadrature and inverse-square candidates. The 72-row coverage ledger names each missing implementation or unresolved expression.
- RQ-005: Wasan, Arabic/Persian, and additional Chinese and Indian texts. Trace exact recurrences and translations, separate approximations from convergent methods, and compare the finite approximation sequences.
- RQ-006: Computer backends and parallel crossover. Quadratic-field splitting, persistent workers, optimized multiplication, adaptive precision and memory measurement. New backends keep the identity ID.

## Measurement record

Existing measurements retain their original research date. New entries have fresh step profiles and target runs; the data distinguish computation, verification and total target-search time. A finite-value accuracy check is not a proof of an infinite identity.

No claim of historical originality or completeness follows from catalogue membership.
