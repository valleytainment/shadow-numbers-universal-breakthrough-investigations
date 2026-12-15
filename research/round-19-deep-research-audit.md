# Round 19 — Deep Research integration: arithmetic barrier and sharper preprint-supported lower exponent

Date: 2026-12-15 ET. Based on the completed Deep Research report, “Project SHADOW — Round 19: The finish-line barrier and a sharper lower exponent.” Imported into the canonical repository from the report text; this is a normalized archival version with stable source URLs, not a byte-for-byte import of the report's ZIP. Base HEAD b5ac9ddd5909ad93b99a939c8312869289ebdf34. No new computational experiment, Lean execution, or independent specialist review in this integration. Preserve prior results and their status.

## Definitions and admissible domain

Positive pairwise coprime a+b=c; D(n)=sum_{p|n}(n/p)v_p(n)u_p for integer weights. B* is the minimum infinity norm with D(a)+D(b)=D(c) and W=aD(b)-bD(a) nonzero. Pasten Conjecture 3.9 excludes one-unit triples with a prime nonunit term (up to order), allowing finitely many additional exceptions. Define beta as the infimum of uniform admissible-triple power exponents for B*. Finite exceptions can be absorbed into a constant. This is an infimum, not necessarily attained.

## P-060 — arithmetic barrier (known implication, not original theorem)

Pasten, Arithmetic derivatives through geometry of numbers, Theorem 4.5 and Corollary 4.6, connects the Small Derivatives Conjecture to Oesterlé abc. A uniform power saving B*=O(c^eta), eta<1, implies a fixed-exponent abc bound for every M>1/(1-eta) (absorb constants by a small exponent slack). Conversely, a fixed abc exponent 1<M<2 implies the Small Derivatives assertion for eta>1-(2-M)/(4M). These implications are prior art. They do not establish equivalence to full classical abc. Round 18 reduces the problem to a fixed-dimensional IP but does not supply the missing uniform arithmetic estimate. Further finite optimization alone is not a proof of that estimate; this is a research boundary, not a theorem that all computational approaches are impossible.

The Deep Research report reviewed AGENTS.md, STATUS.md, PROOFS.md, NEGATIVE_RESULTS.md and the Round 18 derivation. No logical defect found in the additive reconstruction/counting argument. For T=floor(c^delta), retained moduli m_p>T imply p>c^delta. Since product of retained primes divides abc<=c^3, there are at most ceil(3/delta) retained coordinates; at most three small-block aggregates. At delta=1/8, at most 27 integer variables. The bound b_T<=B*<=b_T+O(T log c) remains unchanged. Fixed-dimension tractability given factors does not imply uniform sublinear growth.

## P-061 — improved lower threshold, explicitly dependent on unrefereed analytic input

Round 13 P-035: for a fixed odd prime ell, m=ell^k, choose prime q=1 mod m and form (1,q^2-1,q^2). Both nonunit entries composite, so admissible. The ell-adic valuation of q^2-1 is at least k. Each derivative coefficient in that term is divisible by ell^(k-1). Additivity gives D(q^2-1)=2q*u_q !=0, so ell^(k-1)|u_q and B*>=m/ell.

Published baseline: Banks–Shparlinski, J. Analyse Math. 139 (2019), DOI 10.1007/s11854-019-0060-4, fixed-prime-power least-prime exponent <2.1115, with safe reciprocal range 0.4736 used in Round 13. Keep beta>=0.2368 on the published-input ledger.

New source: Runbo Li, The number of primes in short intervals and numerical calculations for Harman's sieve, arXiv:2308.04458v8 (16 October 2025), Theorem 11, https://arxiv.org/html/2308.04458v8#S7.Thmtheorem11 (canonical full text https://arxiv.org/html/2308.04458v8). The report inspected the author's PDF; this integration independently checked the versioned arXiv HTML statement in section 7. It asserts a von Mangoldt sum lower bound of order x/phi(m) for fixed-prime-power moduli m, x>m^(1/0.4752), and states the associated least-prime consequence. For clarity, prime powers of exponent >=2 contribute O(sqrt(x) log^2 x) globally; this is o(x/phi(m)) when x=m^(1/0.4752+epsilon), since the exponent exceeds 2. Thus, assuming the stated theorem, a prime q=1 mod m exists with q<=m^(1/0.4752+epsilon) for any fixed epsilon>0 and sufficiently large k.

As c=q^2 tends to infinity, B*>=m/ell gives B*>=c^(0.2376-o(1)) in the exponent-transfer sense: for each eta<0.2376, choosing epsilon sufficiently small yields infinitely many admissible triples with B*/c^eta unbounded. Hence beta>=0.2376=297/1250 if Li's theorem holds. This excludes exponents strictly below 0.2376, not necessarily the endpoint. The increment over the published-input lower threshold is 0.0008 (about 0.338% relative).

Status: mathematical transfer follows from P-035 and the stated theorem; Li's analytic proof has not been independently reproduced, and no refereed publication of this improvement was established by this audit. Use “preprint-supported,” not an unqualified upgrade of the conservative published lower bound. No new analytic prime theorem claimed. No novelty assessment completed.

## P-062 — conditional half-exponent re-audit (existing P-028)

Deep Research reconstructed the Round 11 separated-range argument. Outside the excluded one-unit prime family, either two prime blocks give B*=1 or two composite blocks provide pivots p,q<=sqrt(c). P-027 yields the upper scale max(sqrt(c log c), c^(3/2)log(c)/M_eff) with effective radical M_eff=rad(abc)c^(-o(1)). Under classical abc this is O_epsilon(c^(1/2+epsilon)). No logical defect identified in the inspected proof. Pasten's published Theorem 4.5 approaches 3/4 under classical abc; his Theorem 2.8 uses a weaker nondegeneracy requirement and must not be conflated with the nonzero-W theorem. Laniewski–Müller (arXiv:2610.26490) supplies overlapping arithmetic Wronskian/gcd prior art; inspected material does not establish an identical stronger theorem, but full novelty review remains open. This is an additional model-based audit, not independent human peer review or formal verification.

## External abc status

Deep Research inspected OpenAI's December 11 2026 abc manuscript, Sutherland's verification page, and Nature's December 14 coverage. Sutherland reports classical/effective/higher abc comparator checks passing and a separate four-term challenge discrepancy. Formal verification and exact mathematical statement fidelity are distinct; the report did not independently replay the proof. Treat classical abc as an explicit hypothesis in SHADOW's upper bound. This integration does not certify external abc claims or their community acceptance.

## Canonical research status and next gates

- Published-input lower endpoint: beta>=0.2368.
- Preprint-supported lower endpoint: beta>=0.2376, contingent on Li Theorem 11.
- Conditional upper endpoint: beta<=1/2, assuming classical abc and the P-028 derivation.
- No unconditional universal upper exponent below 1 established here; no solution of abc or optimal beta.
- Prior finite experiments and algorithms remain unchanged; no new certificate replay was performed in Round 19 integration.
- Prioritize rigorous formalization and specialist review of P-024/P-027/P-028, then review Li's exact analytic input and seek stronger lower families or genuinely new uniform arithmetic control. Do not expand the already solved benchmark as a substitute for asymptotic proof.

## Stable sources

- H. Pasten, Arithmetic derivatives through geometry of numbers, https://arxiv.org/abs/2106.16165 ; DOI 10.4153/S0008439521000990. Conjecture 3.9, Theorems 2.8 and 4.5, Corollary 4.6.
- W. D. Banks and I. E. Shparlinski, Bounds on short character sums and L-functions with characters to a powerful modulus, https://doi.org/10.1007/s11854-019-0060-4 ; Round 13 source audit.
- Runbo Li, https://arxiv.org/abs/2308.04458 ; pinned text https://arxiv.org/html/2308.04458v8 (section 7, Theorem 11); author's manuscript https://runbolicarey.com/assets/downloads/The_number_of_primes_in_short_intervals_and_numerical_calculations_for_Harman_s_sieve.pdf . Author PDF fetch failed in this integration; pinned arXiv HTML verified the stated exponent. Do not treat statement verification as proof verification.
- R. Laniewski and K. Müller, https://arxiv.org/abs/2610.26490 .
- OpenAI manuscript https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/README.md ; Sutherland https://math.mit.edu/~drew/abc/index.html ; Nature https://www.nature.com/articles/d41586-026-04079-8 . These are report-sourced status observations, not newly independently replayed results.

Deep Research had no repository-write access; this integration commits its findings via the authorized GitHub connection. No background process, new experiment or guaranteed breakthrough claimed.
