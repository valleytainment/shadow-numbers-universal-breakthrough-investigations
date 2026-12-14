# Proof notebook

## P-001 — q-integer addition defect (known elementary identity)
Let a,b be positive integers, S_n(x)=sum_{k=0}^{n-1} x^k in Z[x]. Since S_{a+b}=S_a+x^a S_b and x^a-1=(x-1)S_a, subtracting S_a+S_b gives D=(x-1)S_a S_b. Evaluating at x=1 gives D(1)=0, and differentiating gives D'(1)=ab. This is an exact polynomial proof; novelty not claimed; Lean verification pending.

## P-002 — prime coordinates
By unique factorization, positive integers correspond bijectively to finitely supported vectors of nonnegative prime valuations. Multiplication corresponds to vector addition. Ordinary addition is transported through this bijection; the representation alone does not explain it. Known result.
