# Pi Atlas research log

Research date: 4 December 2026 (America/Whitehorse).

## Scope and identifiers

The first inventory contains 56 executable entries. IDs have the form `PI-FAMILY-NNN` and remain stable when implementation backends or parameter presets change. Families: CLS (classical products and sums), ARC (inverse trigonometric constructions), HYP (hypergeometric series), IMG (the five supplied image rows), DIG (digit-oriented series), ITR (iterations), CMP (conversation combinations), PAR (parameterized expansion), INT (integrals with explicit quadrature rules). Related entries are labelled; this count does not mean 56 unrelated mathematical mechanisms.

## Research checkpoint 1

Transcribed all five image rows and evaluated them independently at 100 decimal working digits. All agree to that working precision after enough terms. This is numerical evidence, not a proof or a priority determination. The creator is credited as Kira Kira, with the supplied image and the linked video as the identification trail.

For the common form

```math
\frac1\pi=\frac1K\sum_{n=0}^{\infty}\frac{(4n)!}{(n!)^4}\frac{A+Bn}{D^n},
```

the limiting term ratio is \(256/D\), so the asymptotic gain is \(\log_{10}(D/256)\). Rows 1–5 yield approximately 2.69714, 5.06476, 6.84541, 9.00695 and 13.85018 decimal digits per term.

## Research checkpoint 2

Opened Ramanujan’s 1914 paper, Bailey’s catalogue, Bellard’s computation paper and digit-extraction article, Brent’s AGM analysis, Brink’s acceleration paper, NIST identities, the Saha–Sinha paper and Rosengren’s proof, and recent half-angle and Ramanujan–Sato research. Source records and precise locators are in `catalogue.json`. The 17 explicit Ramanujan identities are normalized to one Pochhammer convention; normalization is not counted as an extra discovery.

## Numerical checkpoint 1

Every entry now has a numerical implementation. A first run over all 56 entries completed. Small-step errors are expected for slowly converging formulas. The verifier uses exact integer bounds from alternating Machin sums, including accumulated term-rounding and truncation bounds. It does not fetch a stored decimal string of pi. Matching prefixes and absolute-error precision are reported separately.

## Comparison rules

```math
d_N=\max\{0,\lfloor-\log_{10}|p_N-\pi|\rfloor\},\qquad
c_N=\max\{d\in\mathbb{Z}_{\geq0}:\lfloor10^dp_N\rfloor=\lfloor10^d\pi\rfloor\}.
```

The first metric is absolute decimal accuracy; the second is matching digits after the decimal point, with the integer part also required to match. They need not agree. Neither is silently equated with correctly rounded decimal places. Reported counts are capped below working precision. Runtime includes coefficient construction and radical setup; independent verification and target-selection time are recorded separately. Target searches use increasing step counts and do not assert a minimal step count.

## Attribution status at checkpoint 2

The five image identities have numerical support but no independently reviewed proof or exact-priority determination in this edition. The particular nested construction from this conversation is derived in the report; its constituent half-angle, binomial and arctangent identities are established methods. No historical novelty claim is made. The 2026 Sato construction paper is a research lead for expanding the catalogue, not a counted executable entry.


## Research checkpoint 3: exact literature correspondence

The inventory now contains 58 executable entries, adding Guillera’s inverse-square series and a reduced-argument arcsine series. Campbell, Cooper and Ye, *Quadratic irrational analogues of Ramanujan’s series for 1/pi* (2026), Table 7, printed page 45, contains exact equivalents of all five image rows at level 2 with N = 7, 15, 23, 35 and 71. Their equation (2.13), the level-2 coefficient formula following (3.4), and Table 4 supply the normalization. Symbolic checks of the denominator, coefficient ratio and positive normalization pass for all five rows. These results supersede the unresolved literature-match status at checkpoint 2. First historical priority has not been determined.

## Numerical checkpoint 2

All 58 entries were measured at steps 1 through 8, with an independent rational enclosure used for decimal verification. Separate target runs cover all 58 at 100 digits and selected entries at 1,000 and 10,000 digits. Process comparisons use spawned workers so process startup is included on the same basis as the Windows launcher. At the measured sizes, two-process Chudnovsky splitting is slower than serial binary splitting. Capped precision points are excluded from connecting chart lines.


## Delivery checkpoint

The report uses native LaTeX equations throughout and supplies its editable source, all chart assets, the CSV inventory and the canonical JSON catalogue. The app has passed live browser checks for all 58 formula renderings, an actual parallel calculation, precision comparisons, target benchmarks, CSV download and remote hexadecimal verification. The app made no external requests during that check. Desktop and narrow-screen layouts were inspected.

Extended-budget measurements completed the 10,000-digit radical presets. The growing nested preset took approximately 4.43 seconds per fresh computation, compared with approximately 0.012 seconds for Chudnovsky binary splitting on this host. These measurements include setup and exclude the separate independent verification.
