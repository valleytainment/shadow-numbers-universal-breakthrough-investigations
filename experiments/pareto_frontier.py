from math import gcd, isqrt
from functools import reduce
from itertools import product
import json

def fac(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            out.append((p,e))
        p+=1
    if n>1:out.append((n,1))
    return out

def block(n):return [n//p*e for p,e in fac(n)]
def ceil(a,b):return -((-a)//b)
def egcd(a,b):
    if b==0:return a,1,0
    d,x,y=egcd(b,a%b);return d,y,x-(a//b)*y

def interval(x,s,B):
    if s<0:return interval(-x,-s,B)
    if s==0:return None if abs(x)>B else (None,None)
    return ceil(-B-x,s),(B-x)//s

def reach(ks,T,B):
    if not ks:return [] if T==0 else None
    if abs(T)>B*sum(ks) or T%reduce(gcd,ks):return None
    if len(ks)==1:return [T//ks[0]] if T%ks[0]==0 and abs(T//ks[0])<=B else None
    if len(ks)==2:
        a,b=ks;g,x,y=egcd(a,b);x*=T//g;y*=T//g
        l,h=interval(x,b//g,B);l2,h2=interval(y,-a//g,B);lo=max(l,l2)
        return [x+(b//g)*lo,y-(a//g)*lo] if lo<=min(h,h2) else None
    a,*rest=ks;g=reduce(gcd,rest);d=gcd(a,g);step=g//d
    if T%d:return None
    residue=0 if step==1 else (pow(a//d,-1,step)*(T//d))%step
    lo=max(-B,ceil(T-B*sum(rest),a));hi=min(B,(T+B*sum(rest))//a)
    for u in range(residue+step*ceil(lo-residue,step),hi+1,step):
        v=reach(rest,T-a*u,B)
        if v is not None:return [u]+v
    return None

def image(t):
    a,b,c=t;ga,gb,gc=[reduce(gcd,block(n),0) for n in t]
    return gcd(gcd(c*ga*gb,b*ga*gc),a*gb*gc)//gcd(gcd(ga,gb),gc)

def target(t,W,B):
    a,b,c=t;ks=[block(n) for n in t];g=[reduce(gcd,k,0) for k in ks];s=list(map(sum,ks))
    # a*y-b*x=W. x0 in [0,a-1], y0 integral.
    x=0 if a==1 else (-W*pow(b,-1,a))%a;y=(W+b*x)//a;z=x+y
    base=[x,y,z];lo=max(ceil(-B*S-v,n) for S,v,n in zip(s,base,t));hi=min((B*S-v)//n for S,v,n in zip(s,base,t))
    if lo>hi:return None
    # combine congruences n*j=-v (mod g_n); empty blocks enforce exact zero via interval.
    r,m=0,1
    for n,v,G in zip(t,base,g):
        if not G:continue
        d=gcd(n,G)
        if v%d:return None
        p=G//d
        if p==1:continue
        q=(-v//d*pow(n//d,-1,p))%p
        d=gcd(m,p)
        if (q-r)%d:return None
        pp=p//d
        u=0 if pp==1 else ((q-r)//d*pow(m//d,-1,pp))%pp
        r=(r+m*u)%(m*pp);m*=pp
    for j in range(r+m*ceil(lo-r,m),hi+1,m):
        ds=[v+n*j for v,n in zip(base,t)];ws=[reach(k,D,B) for k,D in zip(ks,ds)]
        if all(w is not None for w in ws):
            assert a*ds[1]-b*ds[0]==W and ds[0]+ds[1]==ds[2]
            return {'W':W,'B':max((abs(u) for w in ws for u in w),default=0),'D':ds,'weights':[[p,u] for n,w in zip(t,ws) for (p,e),u in zip(fac(n),w)]}
    return None

def min_target(t,W,cap):
    if target(t,W,cap) is None:return None
    l,h=1,cap
    while l<h:
        m=(l+h)//2
        if target(t,W,m):h=m
        else:l=m+1
    out=target(t,W,l);assert out['B']==l and target(t,W,l-1) is None
    return out

def frontier(t,Bmin,capW):
    # capW is W of any global minimum-norm witness; all greater W dominated.
    delta=image(t); assert delta and capW%delta==0
    # find first feasible W using a finite cap by doubling. Then only seek strict improvements.
    B=1
    while target(t,delta,B) is None:B*=2
    out=[min_target(t,delta,B)]
    for W in range(2*delta,capW+1,delta):
        if out[-1]['B']==Bmin:break
        x=min_target(t,W,out[-1]['B']-1)
        if x:out.append(x)
    assert out[-1]['B']==Bmin
    return out


def slope(t):
    a,b,c=t;sa,sb,sc=map(sum,map(block,t))
    return min(a*sb+b*sa,a*sc+c*sa,c*sb+b*sc)

def at_bound(t,B):
    delta=image(t)
    if not delta:return None
    for W in range(delta,slope(t)*B+1,delta):
        x=target(t,W,B)
        if x:return x
    return None

def independent_min(t,guess):
    if at_bound(t,guess) and not at_bound(t,guess-1):return guess,at_bound(t,guess)
    # independently correct any archived mismatch using a guaranteed finite cap
    cap=max(1,guess)
    while not at_bound(t,cap):cap*=2
    lo=1
    while lo<cap:
        m=(lo+cap)//2
        if at_bound(t,m):cap=m
        else:lo=m+1
    return lo,at_bound(t,lo)

def gen_hits(N):
    # Radical sieve and direct enumeration, independent of the archived generator.
    rad=[1]*(N+1)
    for p in range(2,N+1):
        if rad[p]==1:
            for n in range(p,N+1,p):rad[n]*=p
    return [(a,c-a,c) for c in range(2,N+1) for a in range(1,c//2+1) if rad[a]*rad[c-a]*rad[c]<c and gcd(a,c)==1]

def oracle():
    comparisons=0;triples=0
    for c in range(2,31):
        for a in range(1,c//2+1):
            if gcd(a,c)>1:continue
            t=(a,c-a,c);ks=list(map(block,t));coords=[(i,k) for i,k0 in enumerate(ks) for k in k0];triples+=1
            for B in range(4):
                observed=set()
                for u in product(range(-B,B+1),repeat=len(coords)):
                    ds=[0,0,0]
                    for (i,k),v in zip(coords,u):ds[i]+=k*v
                    W=a*ds[1]-t[1]*ds[0]
                    if ds[0]+ds[1]==ds[2] and W>0:observed.add(W)
                delta=image(t);predicted={W for W in range(delta,slope(t)*B+1,delta) if target(t,W,B)} if delta else set()
                assert observed==predicted,(t,B,observed,predicted)
                comparisons+=1
    return triples,comparisons

def run(path):
    with open(path) as f: old={tuple(r['t']):(r['min'],abs(r['cert']['W'])) for r in json.load(f)['rows']}
    hits=gen_hits(10000);assert set(hits)==set(old)
    triples,comparisons=oracle();rows=[]
    for t in hits:
        B0,W0=old[t];B,w=independent_min(t,B0)
        if B==B0:assert target(t,W0,B) is not None,(t,B0,W0)
        f=frontier(t,B,w['W']);assert f[-1]['B']==B
        rows.append(dict(t=t,archived_min=B0,min=B,delta=image(t),K=slope(t),period=period_certificate(t),frontier=f))
    return dict(small_triples=triples,oracle_comparisons=comparisons,dataset_count=len(rows),min_agreements=sum(r['min']==r['archived_min'] for r in rows),frontier_points=sum(len(r['frontier']) for r in rows),nontrivial_frontiers=sum(len(r['frontier'])>1 for r in rows),period_certificates=len(rows),example_last_slope_failure=example(),rows=rows)


def period_certificate(t):
    from fractions import Fraction as F
    from math import lcm
    a,b,c=t;sa,sb,sc=map(sum,map(block,t));K=slope(t);delta=image(t)
    x=max(F(-sa),F(-a*sb-K,b),F(-a*sc-K,c))
    hi=min(F(sa),F(a*sb-K,b),F(a*sc-K,c));assert x<=hi
    y=(K+b*x)/a;z=x+y
    v=[D*F(delta,K*S) if S else F(0) for D,S in zip((x,y,z),(sa,sb,sc))]
    q=lcm(*(x.denominator for x in v));u=[int(q*x) for x in v]
    ds=[S*w for S,w in zip((sa,sb,sc),u)];B=max(map(abs,u))
    assert ds[0]+ds[1]==ds[2] and a*ds[1]-b*ds[0]==q*delta and B*K==q*delta
    return dict(q=q,step=B,block_weights=u)

def example():
    t=(1,9375,9376);assert slope(t)==12500 and image(t)==50000
    bad=[m for m in range(1,183) if target(t,50000*m,4*m) is None]
    assert max(bad)==165
    return max(bad)

if __name__=='__main__':
    import sys
    from pathlib import Path
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'results'/'exact-round7.json'
    print(json.dumps(run(path),indent=2))
