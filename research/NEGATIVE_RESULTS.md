# Negative results

N-001: q-integer defect contains no independent information beyond input pair (P-003).

N-002: squarefree radical degree cannot discriminate abc quality at fixed c (P-004).

N-003: initial totient cross-check failed because rad(p)=p also holds for squarefree composites. Replaced invalid prime detector with an independent totient sieve, which agrees with enumeration. Preserve this failure to prevent recurrence.

N-004: a high rejection fraction does not establish a faster algorithm; direct radical sieve may dominate for bounded ranges. P-005/P-006 do not make factorization easier and polynomial expansion scales with c. No novelty credit without literature review.

N-005: Round 4 partial filtering has no consistent speed advantage over precomputed radical scan. Radical-ordered generation is much faster locally but prior art. N-006: short arithmetic derivative vectors without nonzero Wronskian do not satisfy the useful nondegeneracy condition; do not optimize the wrong objective.

N-007: (1,11,12) at B=3 admits nonzero weights with zero W but no admissible certificate. N-008: 60 high-quality triples unresolved at B<=8; finite cap cannot establish asymptotic bound. N-009: Pasten's converse yields fixed-exponent abc, not full arbitrary-epsilon abc.

N-010: gcd-minor W image already published in arXiv:2610.26490; not original. N-011: interval/congruence relaxation admits 19 false positives in small oracle domain. For (1,6399,6400), relaxation 9 vs exact 32; (1,9375,9376), relaxed 4 vs exact >32. N-012: nine triples unresolved at cap 32; eight ruled out by relaxation, one by exact search. These are bounded negatives, not global impossibility.

N-013: first JS two-coordinate implementation failed oracle on (1,2,3), B=2; no root-cause claim. Python replacement passed. N-014: even with sufficiently large B, normalized two-generator sets with both generators >1 never reach maximal sum minus one. N-015: minimizing |W| can be misaligned with minimizing norm; (1,9375,9376) requires norm 635 for least W, vs global minimum norm 50. N-016: selected q>1 finite dataset cannot establish uniform bound or causal relationship. Prior-art overlap restricts originality.

N-017: fixed-triple eventual periodicity in W does not imply a uniform sublinear norm bound in c. N-018: benchmark worst observed penalty for minimizing |W| alone is 32.6x (512,3481,3993); no claim of global worst-case bound. N-019: exact W image, three-way scalar bound and general eventual quasi-polynomial IP behavior are prior art; no new general theorem claim.

N-017: generic rank-two rows can force minimum transverse norm N+1; no power saving from rank alone. N-018: large-prime restricted-family argument does not uniformly control smooth triples or large primes isolated in a single-prime block when a=1. N-019: one overlap between consecutive-range test and old benchmark; not a fully independent holdout.

N-020: residue method worsens four benchmark bounds relative to Round 9; use hybrid. N-021: 17 constructive maps hit 200000-state cap; archived witnesses validate bounds but are not fresh residue-box constructions. N-022: small-prime or smooth hypothesis alone supplies no polynomial radical lower bound; asymptotic reduction is conditional unless bounded valuations or other independent arithmetic hypotheses apply.

N-023: separated-range closed bound does not improve optimized Round 9/10 hybrid on any of 321 compared entries (41 equal, 280 worse); expected because exact box threshold dominates the sufficient closed expression. Its value is asymptotic analysis. N-024: effective-radical characterization is not an independent polynomial-growth proof; a universal result still needs arithmetic input. N-025: one-unit singleton lower is subsumed by Laniewski–Müller Proposition 5.2, not a novel result. N-026: Lean/lake absent in runtime; no formal proof execution claimed.

N-027: no universal B*=O(c^eta) for eta<5/24, by explicit infinite-family construction and Chang's published theorem; this refutes a stronger proposed exponent, not Pasten's conjecture of some eta<1. N-028: conditional adaptive cube-root estimate requires suitable primes; cannot assume such pivots always exist. N-029: new large finite examples have lower/upper bounds only, not computed exact minima; three benchmark overlaps. N-030: near-linear least-prime hypothesis is separate from GRH and abc, not proven here.

N-031: prime-free composite-root bound and direct shifted-prime square-divisor transfer did not improve the lower exponent. N-032: balanced residue choice alone failed to attain lower bound in four entries (three distinct triples); alternate residues/archived witness closed them. This does not prove universal attainment. N-033: 48 progression entries represent 35 distinct triples, not 48 independent discoveries. N-034: early arXiv Banks–Shparlinski text lacks improved Linnik exponent; rely on published-result corroborations.

N-035: block-GCD lower bound is not always attained; 1+63=64 has L=1, B*=5. N-036: least nonzero W can require higher norm even on one-unit singleton family; 1+6560=6561 has B*=7, least-W target not attainable at B=7. N-037: saturation condition undecided on four of 35 progression triples, constructive graph closed them. N-038: first result serialization failed; rerun archived. N-039: current large-modulus mean-value results do not directly imply sharper bound for sparse powerful moduli; no exponent improvement established.

N-040: new block-height closed expression beats none of 321 benchmark/consecutive hybrid bounds, though constructive witnesses improve 26/121 benchmark bounds. Its principal value is asymptotic. N-041: fixed-W constructive proximity algorithm not an exact minimizer in general; 26/206 prior Pareto target norms not matched, valid nonminimal witnesses. N-042: smooth-family growth characterization does not imply radical growth or a universal unconditional exponent. Prior global interval unchanged.

N-043: no sharper unconditional lower threshold from prime-free alternatives considered; not an impossibility theorem. N-044: fixed-W tractability does not make enumerating all possible W multiples polynomial, and factoring cost excluded. N-045: 34/35 n-blocks alone feasible at L-1 for progression least target, but full triple not feasible due singleton coordinate forced L; distinguish block and triple optima. N-046: bounded small-item subset-sum with binary multiplicity already established, no novelty or runtime superiority claim for baseline DP.

N-047: original hybrid falsely declared norm 10 exact at 1+675=676 by moving past a W before minimizing it; archived norm 9 correct. Fixed commit 27f84ce, full rerun passes. N-048: LLL not exact universally (9/121 benchmark mismatches, worst observed ratio 15/11); certified approximation only. N-049: practical hybrid still potentially scans exponentially many W; theoretical exact subexponential IP route not executed. N-050: new Hexagon identifiers are not corresponding arXiv IDs; fresh proof claims not independently verified. No new universal exponent.

N-051: selective-support heuristic improves some full-support witnesses but benchmark optimum match 66/121, below Round17 LLL (112/121). N-052: projection is not exact (34 strict small relaxations; 1+9375=9376 relaxed 4 vs true 50), additive error can be loose. N-053: no sharper applicable least-prime exponent found; products-of-primes theorem does not automatically improve previous lower. N-054: fixed-dimensional IP reduction uses established theorem, Lenstra not executed, universal exponent not solved.

N-055: finite solver improvements alone do not establish uniform derivative growth; Pasten's established converse gives a fixed-exponent abc consequence, not equivalence to full classical abc or impossibility of computational proofs. N-056: 0.2376 depends on Li's unrefereed theorem; do not replace the published-input baseline 0.2368 or claim independent analytic proof. N-057: Round 19 report re-audit is not independent specialist peer review, Lean verification or fresh certificate replay; external abc announcements do not remove conditionality in this project.
