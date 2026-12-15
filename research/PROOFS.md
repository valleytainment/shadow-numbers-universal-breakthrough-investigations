# Proof notebook

## P-001 — q-integer addition defect (known elementary identity)
Let a,b be positive integers, S_n(x)=sum_{k=0}^{n-1} x^k in Z[x]. Since S_{a+b}=S_a+x^a S_b and x^a-1=(x-1)S_a, subtracting S_a+S_b gives D=(x-1)S_a S_b. Evaluating at x=1 gives D(1)=0, and differentiating gives D'(1)=ab. This is an exact polynomial proof; novelty not claimed; Lean verification pending.

## P-002 — prime coordinates
By unique factorization, positive integers correspond bijectively to finitely supported vectors of nonnegative prime valuations. Multiplication corresponds to vector addition. Ordinary addition is transported through this bijection; the representation alone does not explain it. Known result.

## P-003 — Information ceiling
D=(x-1)S_a S_b is monic of degree a+b-1, with D'(1)=ab. Thus its degree plus one gives c and its derivative gives ab. The roots of t²-ct+ab reconstruct the unordered pair {a,b}. This is an elementary proof, not a novelty claim: the lift supplies no independent information, although it may offer computational utility.

## P-004 — Cyclotomic obstruction
By S_n=product of Phi_d for d|n,d>1, gcd(S_a,S_b)=S_gcd(a,b). Over Q the factors are separable, so the radical of D has degree a+b-gcd(a,b), and D is squarefree exactly when a,b are coprime. Consequently the radical degree is c-1 for every coprime triple at fixed c; it cannot distinguish integer abc quality. For c=9, pairs (1,8) and (2,7) have integer radicals 6 and 42 but identical polynomial radical degree 8. Known identities; novelty not claimed.

## P-005/P-006/P-007
See [Round 3](round-3-local-geometry.md) for complete elementary discriminant, modular multiplicity and exact screening proofs. Novelty unknown; independent proof review pending.

## P-008/P-009
[Round 4](round-4-candidate-generation.md) documents completeness of known radical-ordered generation and an elementary exact minimum-norm arithmetic derivative worked example. No novelty claim.

## P-010 — bounded block-join equivalence
See [Round 5](round-5-derivative-certificates.md). Elementary exact feasibility via disjoint supports, no novelty claimed.

## P-011–P-013
[Round 6](round-6-wronskian-bounds.md): known W image via gcd minors and scalar norm bound, exact bounded congruence relaxation via CRT, closed-form norm for (1,b,c) with consecutive prime powers. Elementary proofs; no novelty claim.

## P-014–P-017
[Round 7](round-7-exact-minima.md) proves finite cross-block upper bound, exact two-coordinate elimination, specialized central sumset saturation with persistent fringe, and exact norm/W Pareto frontier for a selected triple. Established mathematical ingredients; originality unverified.

## P-018–P-020
[Round 8](round-8-pareto-periodicity.md): exact one-parameter W fiber and finite Pareto completeness; tight real slope and eventual affine periodicity with explicit period; exact stabilization example. No originality claim, general parametric IP prior art.

## P-021–P-023
[Round 9](round-9-sparse-transverse.md): transverse three-coordinate pigeonhole lemma, unconditional power saving on specified large-prime families, generic rank-two obstruction. Elementary derivations, novelty unestablished; no formal Lean verification.

## P-024–P-026
[Round 10](round-10-residue-injective.md): residue-box injectivity, explicit sufficient upper bound and restricted-family asymptotic/weak-abc reduction. Conditional radical hypothesis explicit; bounded-exponent corollary unconditional. Novelty not established, formal verification pending.

## P-027–P-030
[Round 11](round-11-half-exponent.md): separated-range unconditional explicit upper bound; conditional half-exponent under classical abc; effective-radical divisibility and singleton-block lower (related prior exact W/gcd results credited); necessary/sufficient family-growth criterion. Candidate strengthening of Pasten conditional theorem; independent proof review/Lean/novelty pending.

## P-031–P-034
[Round 12](round-12-optimal-exponent.md): elementary admissible progression-family lower bound, unconditional 5/24 exponent barrier using Chang Cor. 11, conditional GRH/near-linear lower transfers, and adaptive conditional upper bound from P-027. Known block-gcd lower ingredient credited; novelty of family/implication unverified.

## P-035–P-037
[Round 13](round-13-block-attainment.md): improved unconditional exponent barrier via fixed odd prime moduli and published Banks–Shparlinski result, composite-root generalization and exact block CRT attainment. Existing block-gcd lower credited; no verified novelty.

## P-038–P-042
[Round 14](round-14-normalized-blocks.md): exact block-gcd factorization, fixed-target residue compression, interval saturation, constructive residue-graph bound and explicit counterexamples to lower-bound and least-W attainment. Prior exact block-gcd results credited; novelty unverified.

## P-043–P-047
[Round 15](round-15-smooth-growth-proximity.md): unconditional block-height existence, smooth-family exponent characterization, fixed-W integer affine line and exact real optimum, uniform additive proximity and Pareto cardinality bound, independent effective-radical upper derivation. Known W-image/CRT/geometry ingredients credited; originality unverified.

## P-048–P-050
[Round 16](round-16-polynomial-fixed-w.md): polynomial-size bounded-small-coefficient sum representation, exact polynomial-bit-complexity fixed-block target and fixed-W norm given factorizations. Standard bounded subset-sum/CRT prior art credited; original novelty unverified. No global variable-W tractability claim.

## P-051–P-055
[Round 17](round-17-global-lattice.md): exact saturated kernel, LLL subpower global approximation and Gram certificate, established-IP randomized exact subexponential reduction, logarithmic dyadic CVP reduction and exact practical hybrid. General lattice/IP algorithms prior art; novelty unverified. Stronger deterministic IP preprint implication explicitly conditional.

## P-056–059
[Round 18](round-18-fixed-dimension-projection.md): restricted-support gcd and constructive bound, selective effective radical theorem, small-prime aggregate relaxation with explicit additive reconstruction, bounded-dimensional exponent equivalence. Lenstra fixed-dimensional IP is established prior art; novelty unverified.

## P-060–P-062
[Round 19 Deep Research audit](round-19-deep-research-audit.md): P-060 records Pasten's established weak-abc implication (prior art); P-061 transfers Li's unrefereed 0.4752 fixed-prime-power theorem to beta>=0.2376; P-062 re-audits existing P-028 conditional half-exponent. These are not three newly independent original theorems. Published lower baseline 0.2368 and conditional upper 1/2 retained; independent specialist/formal review and novelty pending.

## P-063–P-066
[Round 20](round-20-two-block-density.md): unconditional two-block GCD bound and cube-root corollary for squarefree b,c; near-half necessary radical deficiency; convergent effective-deficiency moments for 0<s<1; unconditional exceptional-family counts. Uses prior residue construction and elementary multiplicative convolution. Novelty and formal review unverified; no universal exponent improvement.
