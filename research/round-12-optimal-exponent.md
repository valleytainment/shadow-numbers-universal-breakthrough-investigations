# Round 12 — A positive lower exponent and the conditional upper frontier
Date: 2026-12-15 ET. Preregistration: 84a99d8410d51bc007a1aeab228e64720125bdb6. Novelty unverified. This round derives an unconditional infinite-family lower bound using published analytic number theory, plus conditional consequences and an adaptive refinement of Round 11. It does not prove abc.

## P-031 — congruence-engineered hard triples
For k>=2 let m=2^k and let q be any prime with q=1 mod m. Set (a,b,c)=(1,q^2-1,q^2), n=q^2-1. Then q>=5; both n and q^2 are composite, gcd(n,q^2)=1, and the triple is outside Pasten's excluded family {1,N,prime}. Nondegenerate additive integer-weight derivations exist by the cross-block pair construction P-014. Because q=1 mod 2^k, v2(q+1)=1 and v=v2(n)>=k+1. Every arithmetic derivative coefficient (n/p)v_p(n) is divisible by 2^(v-1): for p!=2 the coefficient contains 2^v, and for p=2 it contains 2^(v-1)*v. If v is even it is divisible by 2^v as well.

Additivity and W!=0 give D(n)=D(q^2)=2q*u_q!=0. Since q is odd, 2^(v-2) divides u_q (strengthened to 2^(v-1) when v is even). Thus
B*(1,q^2-1,q^2) >= 2^(k-1) = m/2.
No assumption about the primality of q-1 or q+1. This elementary implication is a specialization of prior block-gcd bounds (Laniewski–Müller Prop. 5.2) and not a claim to have invented those bounds.

## P-032 — unconditional lower threshold 5/24
Chang, Short character sums for composite moduli, arXiv:1201.0299v2 (2014), Corollary 11, establishes a prime in any reduced class of modulus m with log(P^+(m))/log(m)->0, bounded by m^(12/5+o(1)). Applied to m=2^k and residue 1, the hypothesis holds since log 2/log m=1/k. Choose such a q_k. Since q_k>=m+1, c_k=q_k^2 tends to infinity and the resulting family contains infinitely many distinct triples. Since c_k<=m^(24/5+o(1)), P-031 yields B*>=c_k^(5/24-o(1)). More explicitly, for every eta<5/24, B*/c^eta tends to infinity along this sequence. Thus Pasten's universal admissible-triple Small Derivatives statement is false for every eta<5/24, even with an arbitrary fixed multiplicative constant and finitely many exceptions. No exclusion of eta=5/24 exactly; the o(1) term matters.

Fallback independent of the sharper analytic input: ordinary Linnik with exponent 5 gives q<=C*m^5, so B*>=c^(1/10)/(2*C^(1/5)). Both use published unconditional prime-distribution results, not the abc conjecture. We inspected Chang's Corollary 11 statement, not her full proof; the implication is conditional on the correctness of established cited results in the usual theorem-use sense.

Define beta as the infimum of eta>=0 for which B*=O(c^eta) uniformly on admissible triples (finite exceptions immaterial). Then beta>=5/24 unconditionally, and beta<=1/2 under classical abc via P-028. This interval concerns the optimal exponent, not an assertion that beta is attained.

## P-033 — transfers from stronger least-prime estimates
If the least prime in class 1 mod 2^k is <=m^(L+o(1)) with a fixed L>=1, P-031 gives beta>=1/(2L). Under GRH, standard least-prime bounds give L=2 (log factors absorbed), hence beta>=1/4 conditionally. Under the separate near-linear progression-prime hypothesis q_k<=m^(1+o(1)) along infinitely many k, beta>=1/2. Combined with classical abc and P-028, this would give beta=1/2 exactly as an infimum. The latter prime hypothesis is not known here; do not conflate it with GRH, abc, or actual prime statistics. These are explicit implications, not new proofs of the assumptions. The near-linear hypothesis need only hold for this one sequence of residue classes and an unbounded subsequence.

## P-034 — adaptive conditional exponent
Under classical abc, Round 11 established M=rad(abc)c^(-o(1))>=c^(1-o(1)) on all triples. For any pivots p,q in distinct nonunit blocks, write r=min(p,q), s=max(p,q). Before coefficient normalization U<=c log_2(c)(1/p+1/q), V<=3c log_2(c), H>=M/(pq). Substitute into P-027:
B* <= O_epsilon(c^epsilon max{c^(1/3), (c/r)^(1/2), s})
for each epsilon>0, uniformly with constants depending on the abc constants and epsilon. Indeed sqrt(U) <= sqrt(2c log_2(c)/r), cube root(V+1) is O((c log c)^(1/3)), U/H<=c log_2(c)(p+q)/M<=2s*c^o(1), sqrt((V+1)/H)<=sqrt(pq)*c^o(1)<=s*c^o(1); ceilings harmless.
Hence if cross-block pivots lie in [c^delta,c^(1/2-delta)] for fixed 0<delta<=1/4, B*=O_epsilon(c^((1-delta)/2+epsilon)). If two pivots are c^(1/3+o(1)) in different blocks, B*=O_epsilon(c^(1/3+epsilon)). This identifies sub-half families conditionally. It does not prove that suitable pivots exist in all triples. The prime-square construction explains why one should not assume all families have them. This is an asymptotic refinement, not a new finite solver.

## Forensic audit of P-027–P-030
Read the committed Round 11 proof. Rechecked residue injection (zero-W additive ratio is integral by gcd(a,b)=1; nonpivot differences forced zero), product truncation, both H>=B and H<=B collision cases, pivot choice for prime/nonprime partition, effective radical subpower loss, and singleton lower bound. No mathematical error found in those inspected arguments, but this is the same research agent reviewing its own proof, not independent expert review. Cambridge full-text Pasten Theorem 4.5 states the earlier limiting 3/4 threshold; Theorem 2.8 has a half exponent for weaker nondegeneracy, which must not be conflated with our conditional nonzero-W statement. Pasten Example 3.6 already discusses Mersenne primes, which are excluded from his conjecture. Our family uses composite entries and leverages a different analytic input. Laniewski–Müller already derive exact gcd lower bounds; only the particular progression family/asymptotic transfer is proposed for novelty review. No claim that these lower thresholds are absent elsewhere.

## Executed tests
Node-compatible BigInt code executed in the JS research runtime. For every k=2..32, sequential candidates 1+j*2^k were checked by exact trial division, stopping at the first prime; none hit 10000 candidate cap. Factored q-1 and q+1 separately by trial division; none hit 2-million-divisor cap. Verified all factorizations, composite/nonexcluded triple condition, 2-adic valuation, progression lower bound, parity-strengthened lower, effective radical lower, exact block-gcd lower and constructive pair witness. 31/31 cases passed, 3 rows overlap archived exact benchmark (not independent new minima). Re-evaluated bound intervals for those overlaps. No exact optimization on new large triples. Note preregistration phrase "2^k-1 as exponent" was a typographical ambiguity; intended lower is 2^(k-1), used throughout.
Examples:
k=8, q=257, c=66049: block-gcd lower 128, constructive upper 768.
k=16, q=65537, c=4295098369: block-gcd lower 98304, constructive upper 6488064.
k=24, q=167772161, c=28147498006609921: lower 33554432, constructive upper 503316480.
k=32, q=77309411329, c=5976745080036513546241: lower 25769803776, constructive upper 1939306583162880.
Results are certificates for finite bounds, not evidence that the asymptotic theorem follows from finite data.
Reproduce: node experiments/prime_progression_lower.mjs . Exact large integers are serialized as decimal strings. Archive results/prime-progression-round12.json. No independent Node replay or Lean run this round.

## Sources and novelty
- H. Pasten, Arithmetic derivatives through geometry of numbers, Canadian Mathematical Bulletin 65 (2022), DOI 10.4153/S0008439521000990, arXiv:2106.16165. Full-text mirror https://multimediafluids.uam.elogim.com/core/journals/canadian-mathematical-bulletin/article/arithmetic-derivatives-through-geometry-of-numbers/773C65B65935B90A6F5E60D8570AD04C ; Theorem 4.5, Lemma 4.1, Example 3.6 and discussion of Theorem 2.8.
- R. Laniewski and K. Müller, arXiv:2610.26490, https://arxiv.org/abs/2610.26490 ; abstract and source excerpts, Prop. 5.2 as previously inspected, no complete new proof audit. Block-gcd lower is known.
- M.-C. Chang, Short character sums for composite moduli, https://arxiv.org/abs/1201.0299 ; Corollary 11 of v2, HTML text mirror https://paperzz.com/doc/8902156/short-character-sums-for-composite-moduli (lines 2385–2387). Independent confirmation of smooth-modulus exponent 12/5+epsilon, Linnik 5 and GRH 2+o(1) in https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/plms.12546 . We rely on those stated theorems; no independent analytic proof.
- T. Xylouris, Linniks Konstante ist kleiner als 5 (2018), https://www.mathnet.ru/php/archive.phtml?jrnid=cheb&option_lang=eng&paperid=681&wshow=paper . Linnik fallback, no claim about latest record.
Targeted searches for Pasten/Mersenne/Linnik lower norm did not establish an identical hard-family argument. This is preliminary, not a comprehensive novelty review.

## Next gate
Optimal exponent rather than unbounded generic search. Establish sharper unconditional lower families, test whether any proof can close the 5/24 to 1/2 gap, and obtain expert/Lean review of residue injection and conditional half-exponent. This round does not independently establish universal radical growth or resolve abc. No background task running.
