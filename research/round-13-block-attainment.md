# Round 13 — fixed-prime lower exponent and exact attainment certificates
Date: 2026-12-15 ET. Preregistered at c86a7f5fb08d59cb271b9d5d1797bf8ec873fdaa. All tests executed in the JS research runtime with BigInt. No original-theorem novelty or unconditional universal upper proof claimed.

## P-035 — stronger unconditional lower exponent
Let ell be a fixed odd prime (take ell=3), m=ell^k, k>=2. Choose a prime q congruent to 1 modulo m. For n=q^2-1, c=q^2, v_ell(n)>=k, since ell divides q-1 and not q+1. Every coefficient of D(n) is divisible by ell^(v_ell(n)-1): at ell the coefficient is (n/ell)*v_ell(n), at other primes it contains the full ell-adic valuation. Additivity in (1,n,c) gives D(n)=2q*u_q!=0. Since ell is odd and q coprime to ell, ell^(k-1)|u_q. Thus B*>=m/ell. Both n and c are composite; these triples are Pasten-admissible.

Banks and Shparlinski's published fixed-prime-power least-prime result gives, for any epsilon>0 and all sufficiently large k, a prime q=1 mod ell^k with q<=m^(1/(0.4736-epsilon)). Equivalently use any L>1/0.4736. Baier–Pujahari (2022) corroborate the exponent 0.4736 and its fixed odd prime scope. Then c=q^2 tends to infinity (q>=m+1) and B*>=c^((0.4736-epsilon)/2)/ell. Therefore beta>=0.2368=148/625 unconditionally, as an infimum threshold; this does not exclude the endpoint. It improves Round 12's 5/24 by about 13.664%. Conditional upper beta<=1/2 from P-028 remains unchanged. No new analytic prime theorem proved.

Source caution: the accessible early arXiv rendering of 1605.07553 explicitly states no improved Linnik exponent. The later published paper, zbMATH review, and the independent later papers cite the improved result. Use the published version and corroborations, not the early arXiv wording. Final journal proof not fully re-derived here.

## P-036 — composite-root generalization and its limitation
Let x>1 be any integer with x=1 mod ell^k, ell fixed odd prime, or ell=2 and k>=2. Put n=x^2-1. Then D(x^2)=2x D(x) and additivity gives D(n)=2xD(x)!=0. The same forced divisor argument implies ell^(k-1)|D(x) (for ell=2 use v2(n)>=k+1 to absorb the factor 2). Thus
B* >= ell^(k-1)/(x * sum_{p|x} v_p(x)/p).
If Pminus(x) is the smallest prime factor of x, sum v_p(x)/p <= log_2(x)/Pminus(x). Hence B*>=m Pminus(x)/(ell*x*log_2 x).
This is valid without primality of x. For x prime the exact sum is 1/x and it recovers m/ell. For composite x the additional prime coordinates can give short solutions; being in a residue class alone does not supply polynomial roughness or a near-linear x. A generic sieve on j in x=1+jm of length m^delta, even if it produces roughness m^(delta/2), cannot by that estimate alone guarantee a positive exponent (x may be as large as m^(1+delta)). This is a limitation of that particular argument, not an impossibility theorem for prime-free constructions. The attempted prime-free approach did not improve P-035. Large-square-divisor results for shifted primes are also insufficient by the direct square-root extraction: d^2|q-1 only guarantees d|D(n), giving exponent theta/4 on c=q^2 if d^2>=q^theta. Even theta=1/2+1/700 gives about .12536, below P-035. No claim of comprehensive impossibility.

## P-037 — exact lower-bound attainment via block CRT
For a one-unit triple (1,n,q^h) (or swapped nonunit terms) with consecutive coprime n,q^h and h>=1, define a_p=(n/p)e_p for p|n, K=h*q^(h-1), g=gcd_p a_p, L=g/gcd(g,K). Nonzero additivity forces D(n)=K*u_q!=0, hence L|u_q and B*>=L. This lower bound is already in Laniewski–Müller Prop. 5.2 (credit, not novelty).
Seek a witness at u_q=L, T=K*L. Suppose there is a prime pivot r|n of valuation one. For each p!=r, let d_p=gcd(a_p,p^e_p)=p^(e_p-1)*gcd(p,e_p). Since g divides T and every coefficient a_s for s!=p is divisible by p^e_p, d_p divides g, hence d_p divides T. Solve the reduced congruence
u_p = (T/d_p)*(a_p/d_p)^(-1) mod (p/gcd(p,e_p)).
The inverse exists, and modulus one imposes no constraint. Take balanced integer representatives |u_p|<=floor(m_p/2). Then T-sum_{p!=r} a_p*u_p is divisible by p^e_p for each p!=r, hence divisible by n/r, which equals a_r because e_r=1. Define u_r by exact division. This constructs a valid derivative with W nonzero, u_q=L. It certifies the exact global minimum whenever max_p|u_p|<=L. Other representatives in the same residue classes also work, with the pivot weight recomputed. Failure of this particular certificate does not prove B*>L.

An explicit sufficient condition for attainment is
max_{p!=r} floor(m_p/2)<=L and
r*T/n + (r/2)*sum_{p!=r} e_p <= L.
Indeed triangle inequality gives |u_r| <= r*T/n + r*sum_{p!=r} e_p*|u_p|/p, and |u_p|<=p/2. This criterion can be conservative; using actual signed residues can certify far more cases. The construction is elementary CRT/Diophantine arithmetic. Its novelty and relation to known exact block-gcd methods have not been independently reviewed. It is a certificate, not a universal attainment theorem.

## Executed evidence
Primary preregistered experiment: 31 base-2 progression entries from Round 12 (revalidated primality and factorization), 17 fresh base-3 progression entries k=2..18 found by exact sequential trial division. No candidate/factor caps. 48 entries but only 35 distinct triples, due to repeated least primes for successive moduli and cross-family overlap; do not report 48 unique discoveries. Balanced pivot attempt attained exact forced lower bound in 44 entries (32 distinct triples); all 48 valid upper witnesses. Three entries overlap the Round 7 benchmark, representing two distinct triples. No mismatches.
Supplemental post-registration audit: two nonattaining entries are both q=17, n=288, c=289, with archived min 24 and independently revalidated archived certificate. For q=163 and q=86093443, fixed tiny search over first two n-block weights in [-25,25], solve third by exact division. Found exact L witnesses:
q=163, weights 2:-1,3:1,41:34,163:54; W=17604, B*=54.
q=86093443, weights 2:-3,3:1,21523361:-3587227,86093443:28697814; W=4941387227667204, B*=28697814.
All 48 entries and 35 distinct triples now have verified global minima equal to L; 33 distinct triples not in old Round 7 benchmark. The supplemental test was exploratory, not preregistered, and did not assert minimality until the forced lower bound and exact witness agreed.
Largest verified triple: q=77309411329, n=5976745080036513546240, c=5976745080036513546241, L=25769803776. Certificate weights {2:0,3:-1,5:6,29:12,173:-51,1540949:22094,q:25769803776}, W=3984496719972802756608. All weights bounded by L and additivity exact. The old constructive upper 1939306583162880 is reduced to the exact minimum, about 75255-fold. This is a bound improvement, not measured runtime.
Reproduction from repo root:
node experiments/block_attainment_round13.mjs
node experiments/block_attainment_supplement.mjs
See results/block-attainment-round13.json and results/block-attainment-round13-supplement.json. No independent Node replay, no Lean proof, no runtime benchmark.

## Literature audit (2026-12-15)
- W. D. Banks and I. E. Shparlinski, Bounds on short character sums and L-functions with characters to a powerful modulus, J. Anal. Math. 139 (2019), 239–263, DOI 10.1007/s11854-019-0060-4. Published-result review: https://portal.mardi4nfdi.de/wiki/Item:Q2299475 ; early arXiv rendering https://arxiv.org/abs/1605.07553 is not the correct source for the improved least-prime exponent.
- S. Baier and S. Pujahari, A Bombieri–Vinogradov-type theorem with prime power moduli, Acta Arith. 204 (2022), https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/online/114750/a-bombieri-vinogradov-type-theorem-with-prime-power-moduli ; abstract explicitly corroborates fixed-prime 0.4736 range. 
- Weil zeta functions of group representations over finite fields, Selecta Math. (2024), DOI 10.1007/s00029-024-00934-6, section 5 cites Banks–Shparlinski Theorem 3.6 and least-prime exponent <2.1115; https://link.springer.com/article/10.1007/s00029-024-00934-6 . Independent corroboration, not independent proof replay.
- Largest square divisors of shifted primes, arXiv:2505.23779 (abstract reports theta=1/2+1/700), https://arxiv.org/abs/2505.23779 ; earlier published theta=1/2+1/2000 at https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/online/113750/on-the-largest-square-divisor-of-shifted-primes . Direct transfer weaker than our current threshold.
- Pasten 2022, https://arxiv.org/abs/2106.16165 ; Laniewski–Müller, https://arxiv.org/abs/2610.26490, existing block-gcd lower. Prior-art novelty search incomplete.
No direct verification of final Banks–Shparlinski analytic proof, nor fresh external abc/GRH proof audit. The unconditional threshold uses the established published theorem; stronger near-linear progression assumptions remain separate. The next research gate is either an independent construction producing a larger lower exponent or improved conditional upper theory. No original universal solution or background execution claimed.
