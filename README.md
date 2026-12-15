# Project SHADOW

A research notebook investigating whether richer algebraic, geometric and computational structures yield useful new insights into arithmetic.

Founded 2026-12-14. No original breakthrough is claimed yet. Mathematical projections are not evidence that physical reality is a simulation.

## Navigation
- [Current status](STATUS.md)
- [Research backlog](TODO.md)
- [Timeline](TIMELINE.md)
- [Agent protocol](AGENTS.md)
- [Hypotheses](research/HYPOTHESES.md)
- [Proof notebook](research/PROOFS.md)
- [Source ledger](research/SOURCES.md)
- [Founding session](notebook/2026-12-14.md)
- [Reproducible abc experiment](experiments/abc_scan.py)

Every session must record evidence, negative results, open questions and next steps. Separate proven statements, computational observations, conjectures and novelty claims. Never mistake an encoding of known arithmetic for an explanatory breakthrough.

## Reproduction
From root run `node experiments/abc_crosscheck.mjs`, `python3 experiments/abc_scan.py --limit 1000 --top 10`, and `python3 -m unittest discover -s tests -v`. JavaScript baseline executed in session 2; Python tests pending. See [results](results/abc-1000.json) and [negative results](research/NEGATIVE_RESULTS.md).

## Round 3
[Research report](research/round-3-local-geometry.md) · [results](results/local-geometry-2026-12-14.json). Reproduce with Python 3.13.5 and SymPy 1.14.0: `python experiments/local_geometry.py` (from root). No original mathematical breakthrough claimed.

## Round 4
[Benchmark and proof report](research/round-4-candidate-generation.md) · [results](results/benchmark-round4.json). Run `python experiments/benchmark_round4.py`. Radical-ordered generation is known prior art; local speed comparison only.

## Round 5
[Preregistration](research/round-5-preregistration.md) · [report](research/round-5-derivative-certificates.md) · [certificates](results/derivatives-round5.json) · [Python replay](results/python-regression-round5.md). Run `node experiments/derivative_certificates.mjs` and `python -m unittest discover -s tests -v` from root.

## Round 6
[Preregistration](research/round-6-preregistration.md) · [report](research/round-6-wronskian-bounds.md) · [results](results/wronskian-round6.json). Run `node experiments/wronskian_bounds.mjs` from root. Exact Wronskian image theorem credited to prior art; bounded congruence relaxation validated, novelty unknown.

## Round 7
[Preregistration](research/round-7-preregistration.md) · [report](research/round-7-exact-minima.md) · [complete finite results](results/exact-round7.json). Run `python experiments/exact_diophantine.py` and `python experiments/round7_structural_checks.py`. All 121 benchmark minima certified; not a proof of abc.

## Round 8
[Preregistration](research/round-8-preregistration.md) · [proof and report](research/round-8-pareto-periodicity.md) · [all 206 frontier pairs](results/pareto-round8.json). Reproduce full witnesses and period certificates: `python experiments/pareto_frontier.py > pareto-full.json`. Fixed-triple Pareto enumeration solved; universal small-derivative problem remains open.

## Round 9
[Preregistration](research/round-9-preregistration.md) · [restricted-family theorem and obstruction](research/round-9-sparse-transverse.md) · [results](results/sparse-round9.json). Reproduce: `node experiments/sparse_transverse.mjs`. Universal theorem remains unproved independently.

## Round 10
[Preregistration](research/round-10-preregistration.md) · [residue-injective proof](research/round-10-residue-injective.md) · [results](results/residue-round10.json) · [supplemental audit](results/residue-round10-supplement.json). Reproduce: `node experiments/residue_injective.mjs`. Unconditional bounded-exponent family power saving; conditional weak-abc reduction for all-nonunit triples, not a universal proof.

## Round 11
[Preregistration](research/round-11-preregistration.md) · [conditional half-exponent and effective radical criterion](research/round-11-half-exponent.md) · [BigInt results](results/separated-round11.json) · [independent Python audit](results/round11-independent-audit.json). Candidate improvement to Pasten's conditional theorem, not an independent abc proof. Reproduce: `node experiments/separated_range.mjs`, `python experiments/pareto_frontier.py > pareto-full.json`, `python experiments/round11_independent_audit.py pareto-full.json`.

## Round 12
[Preregistration](research/round-12-preregistration.md) · [optimal-exponent proof and audit](research/round-12-optimal-exponent.md) · [exact finite certificates](results/prime-progression-round12.json). Run `node experiments/prime_progression_lower.mjs`. Unconditional lower threshold 5/24 from Chang's smooth-modulus prime theorem; conditional upper threshold 1/2 under abc; originality unverified.

## Round 13
[Preregistration](research/round-13-preregistration.md) · [fixed-prime lower exponent and CRT attainment proofs](research/round-13-block-attainment.md) · [primary results](results/block-attainment-round13.json) · [supplemental exact minima](results/block-attainment-round13-supplement.json). Reproduce with `node experiments/block_attainment_round13.mjs` and `node experiments/block_attainment_supplement.mjs`. Lower threshold improved to 0.2368 using published Banks–Shparlinski result; exact minima on 35 distinct prime-square triples. Novelty unverified.

## Round 14
[Preregistration](research/round-14-preregistration.md) · [normalized block proofs](research/round-14-normalized-blocks.md) · [experiment](experiments/normalized_block_round14.mjs) · [results](results/normalized-block-round14.json). Exact fixed-target compression to bounded exponent equations, constructive graph certificates, and counterexamples to universal lower-bound attainment. Reproduce: `node experiments/normalized_block_round14.mjs`.

## Round 15
[Block-height preregistration](research/round-15-preregistration.md) · [proximity preregistration](research/round-15-proximity-preregistration.md) · [smooth growth and fixed-W proximity proofs](research/round-15-smooth-growth-proximity.md) · [block-height results](results/block-height-round15.json) · [fixed-W results](results/fixed-w-proximity-round15.json). Reproduce with `node experiments/block_height_round15.mjs` and `node experiments/fixed_w_proximity_round15.mjs`. Smooth-family exponent characterization is unconditional; global exponent remains open.

## Round 16
[Small-coefficient preregistration](research/round-16-preregistration.md) · [Fixed-W preregistration](research/round-16-fixed-w-preregistration.md) · [proofs P-048–050](research/round-16-polynomial-fixed-w.md). Exact deterministic polynomial-bit-complexity fixed-W norm on factored input. Reproduce `node experiments/exact_small_coefficients_round16.mjs` and `node experiments/exact_fixed_w_round16.mjs`. Global W minimization and universal exponent unresolved.

## Round 17
[Preregistration](research/round-17-preregistration.md) · [Global lattice proofs P-051–055](research/round-17-global-lattice.md) · [Exact hybrid results](results/global-lattice-round17.json) · [Independent certificate audit](results/global-lattice-certificate-audit.json). Global deterministic polynomial-time subpower approximation and randomized exact subexponential route on factored input via established integer programming; no general polynomial-time exact claim. Reproduce `node experiments/global_lattice_round17.mjs` and `node experiments/global_lattice_certificate_audit.mjs`.

## Round 18
[Preregistration](research/round-18-preregistration.md) · [Projection preregistration](research/round-18-projection-preregistration.md) · [Proofs P-056–059](research/round-18-fixed-dimension-projection.md). Restricted-support radical bound and fixed-dimensional additive approximation to global minimum, given prime factors. Reproduce `node experiments/selective_support_round18.mjs`, `node experiments/small_prime_projection_round18.mjs`, `node experiments/round18_certificate_audit.mjs`. Universal exponent remains open.

## Round 19 — Deep Research audit
[Integrated report and proofs P-060–062](research/round-19-deep-research-audit.md). Published-input lower threshold 0.2368; preprint-supported improvement 0.2376 if Li Theorem 11 holds; conditional upper threshold 1/2 under classical abc. Round 11 and Round 18 arguments survive model-based re-audit, not independent specialist/formal review. Pasten's established converse identifies the remaining uniform arithmetic barrier; no new numerical experiment or universal proof.

## Round 20 — Unconditional cube-root and sparsity theorems
[Proofs P-063–066](research/round-20-two-block-density.md) · [two-block experiment](results/two-block-cube-root-round20.json) · [GCD moment audit](results/gcd-density-round20.json). With G=max(g_b,g_c), B*=O(log c max(G,(cG)^(1/3))) unconditionally; if b,c squarefree, cube-root growth up to a logarithm. For fixed 1/3<eta<=1/2, exceptional count B*>=c^eta is O_epsilon(X^(3-3eta+epsilon)), or O_epsilon(X^(2-3eta+epsilon)) for a=1. Infinite sparse exceptional families remain possible. Global exponent unchanged; originality and formal review open.
