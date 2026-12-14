import math, json, sys
from collections import Counter
from sympy import Poly, symbols, discriminant
x=symbols('x')
primes=(2,3,5,7,11,13,17,19,23,29,31)
def v(n,p):
    k=0
    while n%p==0:n//=p;k+=1
    return k

def s(n):return Poly(sum(x**i for i in range(n)),x)
def root_multiplicity(poly,p):
    f=Poly(poly,x,modulus=p); d=Poly(x-1,x,modulus=p);k=0
    while f.degree()>0:
        q,r=f.div(d)
        if not r.is_zero:break
        f=q;k+=1
    return k

def run():
    triples=0;local=0
    for c in range(2,21):
        for a in range(1,c//2+1):
            if math.gcd(a,c)>1:continue
            b=c-a; f=Poly(x-1,x)*s(a)*s(b)*s(c)
            assert abs(int(discriminant(f.as_expr(),x)))==a**a*b**b*c**c,(a,b,c)
            triples+=1
            for p in primes:
                assert root_multiplicity(f.as_expr(),p)==p**v(a*b*c,p),(a,b,c,p)
                local+=1
    # exact screening of q>1 using truncated primes and remaining cofactor bounds
    N=2000; rad=[1]*(N+1)
    for p in range(2,N+1):
        if rad[p]==1:
            for n in range(p,N+1,p):rad[n]*=p
    rows=[]
    for B in (3,7,13,31):
        ps=[p for p in primes if p<=B]; nextp=next((p for p in primes if p>B),37)
        lb=[1]*(N+1)
        for n in range(2,N+1):
            r=n
            for p in ps:
                if r%p==0:
                    lb[n]*=p
                    while r%p==0:r//=p
            if r>1:lb[n]*=nextp
        total=hits=reject=0
        for c in range(2,N+1):
            for a in range(1,c//2+1):
                if math.gcd(a,c)>1:continue
                b=c-a; total+=1
                actual=rad[a]*rad[b]*rad[c]<c
                excluded=lb[a]*lb[b]*lb[c]>=c
                assert not(actual and excluded)
                hits+=actual;reject+=excluded
        rows.append(dict(B=B,total=total,hits=hits,rejected=reject,survivors=total-reject,false_negatives=0))
    return dict(python=sys.version.split()[0],sympy=__import__('sympy').__version__,discriminant_triples=triples,local_multiplicity_checks=local,screening=rows)
if __name__=='__main__':print(json.dumps(run(),indent=2))
