# Negative results

N-001: q-integer defect contains no independent information beyond input pair (P-003).

N-002: squarefree radical degree cannot discriminate abc quality at fixed c (P-004).

N-003: initial totient cross-check failed because rad(p)=p also holds for squarefree composites. Replaced invalid prime detector with an independent totient sieve, which agrees with enumeration. Preserve this failure to prevent recurrence.

N-004: a high rejection fraction does not establish a faster algorithm; direct radical sieve may dominate for bounded ranges. P-005/P-006 do not make factorization easier and polynomial expansion scales with c. No novelty credit without literature review.
