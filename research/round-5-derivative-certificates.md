# Round 5 — exact arithmetic derivative certificates

Preregistered at 7e7ac0ff827fe6f4a4453e6df21bfe6502cb3970. All prescribed ranges completed twice in JS tool runtime (first repository write failed due to tool-call limit; rerun before committing). No performance or novelty claim.

## Literature and corrected scope
Pasten arXiv:2106.16165v3, Conjecture 1.2/3.9, Lemma 4.1, Theorem 4.5, Corollary 4.6: sublinear nonzero-W norm outside stated exceptions implies fixed-exponent Oesterle abc for M>1/(1-eta). Full Masser-Oesterle abc implies the small-derivatives statement; converse as stated is weaker. Primary text inspected; not full proof reviewed. https://arxiv.org/pdf/2106.16165 . Newer https://arxiv.org/abs/2610.26490 reports exact Wronskian image and certified minimal norms for five triples; primary PDF/HTML inaccessible this session. No novelty established.

## P-010 — exact block-join feasibility
For coprime positive a+b=c, prime supports are disjoint. For n in {a,b,c}, A_n(B) is the set of reachable integers sum_{p|n}(n/p)v_p(n)u_p, |u_p|<=B integral; A_1={0}. Each is the iterative Minkowski sum of finite arithmetic progressions. One witness per reachable value suffices. Certificate exists iff x in A_a, y in A_b, z in A_c satisfy x+y=z and ay-bx!=0. Necessity by definition, sufficiency by concatenating independent witnesses. Join two smallest sets and look up third. Monotone in B, first feasible bound exact minimum after exhaustive smaller bounds. Known elementary subset-sum technique; not polynomial-time. Set sizes/storage can grow exponentially. Safe integer arithmetic restricted to tested c<=10000, B<=8.

## Results
139 small coprime triples; 556 exhaustive oracle decisions agree. Direct scan recovers 121 high-quality triples; 61 exact minima <=8, 60 unresolved above cap. Histogram {"1":1,"2":2,"3":5,"4":9,"5":8,"6":14,"7":11,"8":11}. Degenerate control {"t":[1,11,12],"B":3}. All emitted witnesses independently re-evaluated from weights. Controls [{"t":[3,125,128],"min":6,"cert":{"d":[-2,450,448],"W":1600,"weights":[[3,-2],[5,6],[2,1]]}},{"t":[1,80,81],"min":4,"cert":{"d":[0,-432,-432],"W":-432,"weights":[[2,-3],[5,3],[3,-4]]}},{"t":[1,2400,2401],"min":null,"cert":null}]. Full certificates in results/derivatives-round5.json. Reproduce: node experiments/derivative_certificates.mjs. Independent Node replay and older Python replay still pending. No claim of asymptotic bound, original theorem or proof of abc.

## Next gate
Obtain competing paper full text, audit theorem-level restrictions on transverse minima, independent replay and resource profiling; avoid merely raising brute-force cap. No ongoing process or scheduled research.
