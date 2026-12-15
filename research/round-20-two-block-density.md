# Round 20 — Unconditional two-block cube-root bound and exceptional-set sparsity

Date: 2026-12-15 ET. Baseline: Round 19, c84f396e3a0192e7934bfc2885a30ed61d181570. Preregistrations 6efa068fd55d28e1881818b34ed185dfeed550dc and 9f99ac8682aa18e1ab1b67144721b20f0d9371cf. The new theorems are unconditional consequences of earlier elementary constructions; novelty and external specialist review unverified. No improved global lower endpoint or independently solved abc. No Lean/lake executable available in current container.

## Notation and domain
Let 1<=a<=b, a+b=c>=3, gcd(a,b)=1. Integer arithmetic derivative D(n)=sum_{p|n}(n/p)e_p u_p, e_p=v_p(n); B* is the minimum infinity norm subject to additivity and W=aD(b)-bD(a)!=0. This round constructs derivatives with D(a)=0 and D(b)=D(c)!=0, even if a is nonunit. The b,c blocks are coprime, nonunit and comparable (c/2<=b<c).
Write A_p=(n/p)e_p, g_n=gcd A_p, m_p=p/gcd(p,e_p), h_p=e_p/gcd(p,e_p), M_n=product m_p, d_n=gcd h_p, j_p=h_p/d_n, P_n=max m_p, S_n=sum A_p, J_n=max j_p, k_n=omega(n). P-038 gives g_n=(n/M_n)d_n and A_p=g_n*(M_n/m_p)*j_p. P-041 gives constructive norm at target T divisible by g_n at most ceil(|T|/S_n+P_n*(J_n+(k_n+1)/2)); S_n>=n/P_n. Put G=max(g_b,g_c), L=ceil(log_2 c).

## P-063 — two-block GCD upper bound

The explicit bound is
B* <= 8 L G X, X=max(1,ceil((c/G^2)^(1/3))).
Consequently B* = O(log c * max(G,(cG)^(1/3))) uniformly, with an absolute implied constant. This holds regardless of the prime factors of a, even in the excluded unit-prime family (but not (1,1,2), where no transverse derivative exists). We prove the bound in three exhaustive cases. All roots are of positive reals; ceilings are integer ceilings. Since c>=3, L>=2, G,X>=1 and c<=G^2 X^3.

Case I: a block s in {b,c} has P_s<=X. Pick any prime coordinate of the other block n, with coefficient A<=cL. Let T=lcm(g_s,A). Set that coordinate to T/A<=g_s<=G and the other weights in n to zero. Reconstruct D(s)=T using P-041. Since s>=c/2, T/S_s<=g_s A P_s/s<=2GLX; the additive reconstruction cost is <=2LX because J_s,k_s<=L. Thus the norm is <=4GLX+1<=8GLX. Both derivatives equal positive T, and W=aT!=0.

Case II: both P_b,P_c>X. Choose a pivot prime in each attaining its largest effective modulus. Define H=(M_b/P_b)(M_c/P_c), the product of nonpivot moduli. If H<X, the pivot coefficients A_b=g_b*(M_b/P_b)*j_b and A_c=g_c*(M_c/P_c)*j_c are each <=GLH<GLX. The exact two-coordinate common-target witness sets the two pivot weights to A_c/gcd(A_b,A_c) and A_b/gcd(A_b,A_c). It has norm <=GLX and positive common derivative.

Case III: both P_b,P_c>X and H>=X. Apply P-027's separated-range residue argument to just the two active blocks. For the unnormalized signed row let U=A_b+A_c and V=sum_{nonpivots} A_p(m_p-1). The box has pivot widths B and nonpivot widths min(B,m_p-1). Its projection onto the signed additivity row has at most BU+V+1 integer values. The pair of signed additivity and W projections is injective: if both agree on two box points then D(a)=0 and equality of W and additivity implies both active derivative differences vanish; multiplying logarithmic derivatives by radicals and reducing modulo each nonpivot prime forces m_p to divide the corresponding weight difference, which must be zero by the restricted width. The remaining pivot difference in each block is then zero. Hence a collision in additivity yields a nonzero-W difference. Cardinality is at least (B+1)^2 min(B+1,H). Exactly as in P-027, the integer
B0=max(ceil sqrt(2U), ceil cbrt(2(V+1)), ceil(2U/H), ceil sqrt(2(V+1)/H))
suffices for strict collision, both when H>=B0 and when H<=B0.
Now U<=2cL/X, since p>=m_p>P threshold; V<=2cL, since A_p(m_p-1)<=n e_p and sum e_p<=L per block. Also U/H<=GL*(1/(M_b/P_b)+1/(M_c/P_c))<=2GL. Using c<=G^2 X^3 and H>=X gives sqrt(2U)<=2GX sqrt(L), cbrt(2(V+1))<=2GLX, 2U/H<=4GL, and sqrt(2(V+1)/H)<=sqrt(4G^2 X^2 L+2)<=3GLX. Taking ceilings leaves B0<=8LGX. This proves the theorem.

## P-064 — squarefree and near-half families

If b,c are squarefree, g_b=g_c=1, hence B*=O(c^(1/3) log c) unconditionally. More generally if G<=C c^gamma for fixed gamma>=0 then
B*=O(log c * c^max(gamma,(1+gamma)/3)).
For gamma<1/2 this exponent threshold is strictly below 1/2. In particular G<=C c^(1/2-epsilon) for 0<epsilon<=1/2 yields B*=O(c^(1/2-epsilon/3) log c). This is a restriction on hard families, not a universal gamma bound. If B*>=c^(1/2-o(1)) on a sequence, then G>=c^(1/2-o(1)) by inversion of P-063; along a subsequence one of b,c has that large GCD. Since g_n=(n/M_n)d_n, d_n<=log_2 c, and R_n/M_n=c^o(1) uniformly (P-028), that block has ordinary radical <=c^(1/2+o(1)). Thus near-half norm growth forces substantial arithmetic deficiency in at least one of the two large blocks. The theorem gives a new sufficient condition independent of abc, and does not resolve global beta.

## P-065 — finite moments of effective deficiency

For fixed real 0<s<1 define F_s(n)=(n/M_n)^s, F_s(1)=1. This is multiplicative. At prime power p^e (e>=1), F_s(p^e)=p^(s(e-1)) unless p divides e, in which case it is p^(se). The local values are nondecreasing with e, since the exponent before multiplying by s is either e-1 or e. Define multiplicative h_s by h_s(1)=1 and h_s(p^e)=F_s(p^e)-F_s(p^(e-1))>=0. Telescoping at each prime gives F_s=1*h_s (Dirichlet convolution).
We have
sum_{n<=X} F_s(n) <= X sum_{d>=1} h_s(d)/d.
The latter series has a finite Euler product. Indeed h_s(p)=0; the sum of h_s(p^e)/p^e for e>=2 is bounded by the corresponding sum of F_s(p^e)/p^e. The ordinary terms are bounded by sum_{e>=2} p^(-s-e(1-s)) = O_s(p^(s-2)); exceptional terms are bounded by sum_{e>=p} p^(-e(1-s)) = O_s(p^(-p(1-s))). Both bounds sum over primes for every fixed s<1. Nonnegativity permits the Euler product and all sum interchanges by monotone convergence. Therefore
sum_{n<=X} (n/M_n)^s = O_s(X).
Since g_n=(n/M_n)d_n and d_n<=log_2 n for n>=2,
sum_{2<=n<=X} g_n^s = O_s(X (log X)^s).
Markov gives #{2<=n<=X:g_n>=Y} <= O_s(X(log X)^s/Y^s). In particular for any fixed gamma>0, A>=0, epsilon>0, the count for Y=X^gamma/(log X)^A is O_{gamma,A,epsilon}(X^(1-gamma+epsilon)), choosing s<1 sufficiently close to 1 and absorbing log factors. This is a moment theorem for the effective deficiency (and GCD with logarithmic loss), not a proof that all n have small GCD. We do not claim bounded first moment at s=1.

## P-066 — unconditional exceptional-set counting

Fix 1/3<eta<=1/2 and gamma=3eta-1>0. By P-063, B*>=c^eta implies either G>=c^eta/(C log c) or G>=c^(3eta-1)/(C log c)^3, with an absolute C (enlarge as needed). As gamma<=eta, either condition implies G>=C' c^gamma/(log c)^3 for a fixed positive C'. In a dyadic range X/2<c<=X, at least one n in {b,c} lies in [X/4,X] with g_n>=C'' X^gamma/(log X)^3. P-065 bounds the number of such n by O_{eta,epsilon}(X^(1-gamma+epsilon)). For fixed b or c there are at most X possible remaining terms (ignore coprimality, which only increases count), so the number of coprime ordered-by-a<=b triples in this range with B*>=c^eta is O(X^(2-gamma+epsilon)). For a=1 a fixed n in {b,c} determines the other term and gives at most two triples, so the corresponding count is O(X^(1-gamma+epsilon)). Sum over dyadic ranges up to X; exponents positive for eta<=1/2, yielding:
#{a+b=c<=X, 1<=a<=b, gcd(a,b)=1, B*>=c^eta} = O_{eta,epsilon}(X^(3-3eta+epsilon));
#{1+b=c<=X, B*>=c^eta} = O_{eta,epsilon}(X^(2-3eta+epsilon)).
Finite degenerate c=2 excluded. These counts also bound the admissible subfamily. Thus at eta=1/2 the respective upper counts are O(X^(3/2+epsilon)) and O(X^(1/2+epsilon)). In particular for every fixed 0<delta<=1/6, all but a power-saving exceptional set have B*<c^(1/3+delta), in both the full triple population (size Theta(X^2)) and one-unit population (size Theta(X)). No conclusion that exceptional sets are finite, or that beta<=1/3. Infinite sparse hard families are compatible with every result here.

## Executed evidence
Experiment A: exact JS BigInt; 1521 small c<=100, 121 archived high-quality, 200 consecutive pairs 1000<=b<1200, 35 distinct progression cases using q±1 factors. 1877 entries, 1867 distinct; 756 squarefree b,c entries (693 small,63 consecutive). All 1877 constructed witnesses verified against original full rows; zero cap hits, 552 independent small original-weight boxes (138 nondegenerate triples c<=30, B=0..3). Box collision tests use exact cardinality and range. For large-H case first try constructive least common target and exact pivot pair, then enumerate residue box until collision, cap 200000. Max scan count 13466. This is not a runtime comparison or global optimizer. The large progression minima all reconstructed, not new minima; 17/121 benchmark minima attained, reflecting two-block restriction, so retain previous global hybrid. All closed bounds <=8LGX and no contradictions with archived minima.
node experiments/two_block_cube_root_round20.mjs
results/two-block-cube-root-round20.json
Experiment B: independent smallest-prime-factor sieve for n<=100000. 266400 local monotonicity checks, 99999 effective deficiency and gcd identities each, 100000 exact integer convolution identities (s=1, used only to test algebra, NOT bounded moment at s=1). Diagnostic half-moment means 1.704,2.014,2.227,2.360 for X=100,1000,10000,100000. GCD tail counts at N=100000: g>=10:15837; g>=100:3050; g>=1000:476. Floating half moments are illustrative only; analytic theorem follows from Euler product, not diagnostics.
node experiments/gcd_density_round20.mjs
results/gcd-density-round20.json
No independent external runtime replay or Lean execution.

## Literature and negative results
Pasten, Arithmetic derivatives through geometry of numbers, arXiv:2106.16165, https://arxiv.org/abs/2106.16165 ; exact admissible domain and nonzero W definition inspected. Laniewski–Müller arXiv:2610.26490, https://arxiv.org/abs/2610.26490 , exact block gcd/W image overlaps prior ingredients. New related preprint located: Tao Lin, Minkowski Bounds for Pasten's Arithmetic Derivative Lattices in the Squarefree Subfamily, Zenodo DOI 10.5281/zenodo.21988037 (2026-09-02). Indexed abstract https://globalresearchspace.com/space?star=W7203671089 reports squarefree partition-dependent bounds and Lean checks; primary DOI was inaccessible here. The present theorem needs only b,c squarefree, not a, and uses a different explicit two-block construction, but full proof-level overlap and novelty cannot be determined from the abstract. Related Valency manuscript https://hub.valency.io/works/W_bbvneqjw reports weighted arithmetic derivative approach, residual family and density of abc quality (different quantity from B*); author reports earlier falsified claims. Indexed text only, no external theorem relied on. Moment argument is elementary multiplicative convolution, not claimed original as a general number-theory tool.
Exploratory prime-free lower family search (Pell-type square pairs, composite roots, shifted prime powers) did not yield a stronger uniform lower exponent. A square root with many small prime factors can have derivative coefficients of order its size, so merely forcing a large common divisor of derivative values does not force a large weight. No impossibility theorem. MathOverflow https://mathoverflow.net/questions/419970/ specifically poses the fixed-prime-power liminf least-prime question; no stronger applicable theorem verified in this round. Published-input beta>=0.2368; preprint-supported beta>=0.2376 assuming Li Theorem 11; beta<=1/2 conditional on classical abc and P-028. Unconditional universal growth exponent unresolved. Full originality review, independent specialist proof review, formal verification remain open. No background task.
