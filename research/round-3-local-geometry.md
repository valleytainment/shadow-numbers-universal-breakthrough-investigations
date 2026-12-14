# Round 3 — 2026-12-14: local-to-global geometry and lossless screening

## External evidence and community
- Scholze, MathOverflow answer 2026-12-10, edited 12-12: https://mathoverflow.net/questions/518553/would-a-shtuka-over-operatornamespec-bbb-z-prove-effective-results-in-numbe/519575 . He explicitly has no knowledge of Alpöge's proofs, suggests arithmetic differentials and a Weil-type incarnation of Spec Z; distinguishes OpenAI methods from his work.
- OpenAI public history 2026-12-12: https://github.com/openai/math/blob/main/history.md . 12 manuscripts, families 382–384; tensor geometry explicitly associated with transcendence, not assume all proofs use same method.
- Independent verification by Andrew Sutherland: https://math.mit.edu/~drew/abc/index.html . ClassicalABC, EffectiveABC and SharpHigherABC pass every reported check; MinimalFourTermException fails two comparators due to auxiliary proof-term mismatch, passes eight others. Statement fidelity separate. Do not claim we ran their proof checkers.
- Nature 2026-12-14: https://www.nature.com/articles/d41586-026-04079-8 . Secondary contemporary context.
- Reddit 2026-12-11: https://www.reddit.com/r/mathematics/comments/1yiihch/scholze_on_alpoges_recent_results_and_related_math/ . Community values accessible explanation; anecdotal not consensus/proof.
- Buium and Simanca, arithmetic partial differential equations: https://arxiv.org/abs/math/0605107 . Fermat quotient operator; preexisting arithmetic differential geometry. Do not reinvent it under a new name.
- Habiro rings: https://arxiv.org/abs/2412.04241 . Established bridge to quantum invariants, not physical ontology.
- Cyclotomic resultants: https://mathworld.wolfram.com/CyclotomicPolynomial.html . Classical ingredients for P-005.
- ABC computational context: https://mathworld.wolfram.com/abcConjecture.html and https://nitaj.users.lmno.cnrs.fr/abc.html ; continued fractions/lattice reduction and extensive prior search. Our small experiment is not a record search.
- Recent related discriminant direction: https://arxiv.org/abs/2612.15853 (abstract only, not independently verified).
- Scholze's discussion and contemporary verification are more useful than viral headlines. No full manuscript proof audit performed.

## P-005 / P-006
For positive pairwise coprime a,b,c with a+b=c, define F=(x-1)S_a S_b S_c, S_n=(x^n-1)/(x-1).
Absolute discriminant is a^a b^b c^c; radical is rad(abc).
Proof: |disc(x^n-1)|=n^n. Product discriminant identity and res(x-1,S_n)=n yield |disc(S_n)|=n^(n-2) for n>=2; n=1 has S_1=1 and contributes 1. For coprime m,n, res(S_m,S_n)=1: over nontrivial m-th roots z, S_n(z)=(z^n-1)/(z-1); raising to n permutes those roots, so product is 1. Multiplying pairwise resultant squares and each discriminant gives formula.
In F_p, n=p^k u with p not dividing u gives x^n-1=(x^u-1)^(p^k); x^u-1 has simple root at 1, so S_n has multiplicity p^k-1 there. At most one of a,b,c has p dividing it. Hence F root multiplicity is p^v_p(abc), including 1 when p does not divide abc. Not a new ontology or abc proof. Classical ingredients; exact formulation novelty unverified.

## P-007 — rigorous filter
For a prime cutoff B, remove all powers of primes <=B from n, leaving r. Let L_B(n) be product of small primes dividing n, times the next prime >B if r>1. Then L_B(n)<=rad(n), including n=1. Every residual prime is >=next prime. For pairwise coprime triples, product of L bounds rad(abc). For quality >1, reject if product >=c. General rational threshold q>u/v (positive integers u,v) reject if product^u >= c^v. No floating-point comparison needed. This is a classical-style partial factorization sieve, not a claimed novel algorithm.

## Executed experiment
Command: python experiments/local_geometry.py (Python 3.13.5, SymPy 1.14.0). Executed in isolated container. Exact polynomial discriminants: 64 triples c<=20; modular root division checks: 704, primes through 31. Screening c<=2000, unordered coprime pairs including (1,1,2): 608294 triples, 40 actual q>1 hits. B=31 rejects 608059, retains 235 including all 40. No runtime superiority measured: full enumeration is still quadratic; small-bound precomputed radical sieve is cheap. No holdout or external review; exact rejection proof applies beyond test. No formal Lean run. No preregistration; exploratory run labeled accordingly.

## Red team and next gate
P-005/P-006 transfer factorization into polynomials but do not avoid factorization cost. Polynomial degree 2c-2 is prohibitive at large c; use symbolic formula, never expand for large integers. P-007 eliminates most candidates in this bounded range but must be compared against direct radical sieve and ABC@Home/Demeyer algorithms; do not confuse rejection rate with speed. For high q, candidate-generating rather than exhaustive algorithm is priority. Cross-disciplinary insight: local observations recover arithmetic data (tomography); lossless filtering resembles database query pushdown; proof obligations distinguish kernel replay from semantic fidelity (formal methods).
Next: source-audit existing abc enumeration algorithms, benchmark wall-clock/peak RAM against direct sieve at multiple sizes, then independently review P-005–007 and investigate arithmetic differential geometry/tensor geometry at theorem level. No original breakthrough claimed.
