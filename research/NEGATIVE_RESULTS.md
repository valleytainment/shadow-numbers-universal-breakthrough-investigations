# Negative results

N-001: q-integer defect contains no independent information beyond input pair (P-003).

N-002: squarefree radical degree cannot discriminate abc quality at fixed c (P-004).

N-003: initial totient cross-check failed because rad(p)=p also holds for squarefree composites. Replaced invalid prime detector with an independent totient sieve, which agrees with enumeration. Preserve this failure to prevent recurrence.

N-004: a high rejection fraction does not establish a faster algorithm; direct radical sieve may dominate for bounded ranges. P-005/P-006 do not make factorization easier and polynomial expansion scales with c. No novelty credit without literature review.

N-005: Round 4 partial filtering has no consistent speed advantage over precomputed radical scan. Radical-ordered generation is much faster locally but prior art. N-006: short arithmetic derivative vectors without nonzero Wronskian do not satisfy the useful nondegeneracy condition; do not optimize the wrong objective.

N-007: (1,11,12) at B=3 admits nonzero weights with zero W but no admissible certificate. N-008: 60 high-quality triples unresolved at B<=8; finite cap cannot establish asymptotic bound. N-009: Pasten's converse yields fixed-exponent abc, not full arbitrary-epsilon abc.
