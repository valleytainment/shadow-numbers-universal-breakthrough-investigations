from __future__ import annotations
import itertools, json, math, sys
from pathlib import Path
from functools import lru_cache

@lru_cache(None)
def factor(n):
    result=[]
    for p in range(2,math.isqrt(n)+1):
        if p*p>n: break
        e=0
        while n%p==0: n//=p;e+=1
        if e:result.append((p,e))
    if n>1:result.append((n,1))
    return tuple(result)

def rad(n):return math.prod(p for p,e in factor(n))
def effective(n):return math.prod(p for p,e in factor(n) if e%p)
def ceil(x,y):return -(-x//y)
def sqrtceil(x):return math.isqrt(x-1)+1 if x else 0
def cbrtceil(x):
    lo,hi=0,1
    while hi**3<x:hi*=2
    while lo+1<hi:
        m=(lo+hi)//2
        if m**3>=x:hi=m
        else:lo=m
    return hi if x else 0

def analyze(t):
    a,b,c=t
    coords=[(i,p,(1 if i<2 else -1)*(n//p)*e,p//math.gcd(p,e)) for i,n in enumerate(t) for p,e in factor(n)]
    g=math.gcd(*(q[2] for q in coords));coords=[(i,p,A//g,m) for i,p,A,m in coords]
    S=sum(abs(q[2]) for q in coords)
    pair_bounds=[];old_bounds=[];new_bounds=[];checked=better=worse=0
    for i,j in itertools.combinations(range(len(coords)),2):
        if coords[i][0]==coords[j][0]:continue
        others=[q for k,q in enumerate(coords) if k not in (i,j)]
        U=abs(coords[i][2])+abs(coords[j][2]);V=sum(abs(A)*(m-1) for _,_,A,m in others);H=math.prod(m for _,_,_,m in others)
        B=max(sqrtceil(2*U),cbrtceil(2*(V+1)),ceil(2*U,H),sqrtceil(ceil(2*(V+1),H)))
        widths=[B if k in (i,j) else min(B,q[3]-1) for k,q in enumerate(coords)]
        assert math.prod(w+1 for w in widths)>1+sum(w*abs(q[2]) for w,q in zip(widths,coords)),(t,i,j,B)
        old=max(sqrtceil(S+1),ceil(S+1,H));pair_bounds.append(max(abs(coords[i][2]),abs(coords[j][2]))//math.gcd(coords[i][2],coords[j][2]))
        new_bounds.append(B);old_bounds.append(old);checked+=1;better+=B<old;worse+=B>old
    return min(min(pair_bounds),min(new_bounds)),min(min(pair_bounds),min(old_bounds)),checked,better,worse

def stats(ts):
    rows=[analyze(t) for t in ts]
    return dict(count=len(rows),pivotChecks=sum(r[2] for r in rows),betterSamePivot=sum(r[3] for r in rows),worseSamePivot=sum(r[4] for r in rows),betterOldClosed=sum(r[0]<r[1] for r in rows),equalOldClosed=sum(r[0]==r[1] for r in rows),worseOldClosed=sum(r[0]>r[1] for r in rows))

def main():
    archive=json.loads(Path(sys.argv[1]).read_text())
    small=[(a,c-a,c) for c in range(3,101) for a in range(1,c//2+1) if math.gcd(a,c)==1]
    consecutive=[(1,n,n+1) for n in range(1000,1200)]
    # Independent direct enumeration of complete q>1 set.
    rs=[0]+[rad(n) for n in range(1,10001)]
    benchmark=[(a,c-a,c) for c in range(2,10001) for a in range(1,c//2+1) if rs[a]*rs[c-a]*rs[c]<c and math.gcd(a,c)==1]
    assert set(benchmark)=={tuple(row['t']) for row in archive['rows']}
    witness_checks=singleton_checks=0
    for row in archive['rows']:
        t=tuple(row['t']);a,b,c=t;M=math.prod(effective(n) for n in t)
        bound=analyze(t)[0];assert bound>=row['min']
        for f in row['frontier']:
            w=dict(f['weights']);ds=[sum(n//p*e*w.get(p,0) for p,e in factor(n)) for n in t];W=a*ds[1]-b*ds[0]
            assert W==f['W'] and W!=0 and ds[0]+ds[1]==ds[2] and max(map(abs,w.values()))==f['B']
            assert W%(a*b*c//M)==0
            assert all(d%(n//effective(n))==0 for n,d in zip(t,ds))
            if a==1:
                for s,n in ((b,c),(c,b)):
                    if len(factor(s))==1:
                        q,k=factor(s)[0];d=n//effective(n)
                        assert abs(w[q])>=d//math.gcd(d,k);singleton_checks+=1
            witness_checks+=1
    out=dict(small=stats(small),benchmark=stats(benchmark),consecutive=stats(consecutive),frontierWitnessChecks=witness_checks,singletonCoordinateChecks=singleton_checks,python=sys.version.split()[0])
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
