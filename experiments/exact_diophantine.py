import json, math
from itertools import product

def gcd(a,b): return math.gcd(a,b)
def factors(n):
    out=[]; p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            out.append((p,e))
        p+=1
    if n>1:out.append((n,1))
    return out
def coords(t):
    a,b,c=t
    return [(p,i,(-1 if i==2 else 1)*(n//p)*e,(-b if i==0 else a if i==1 else 0)*(n//p)*e) for i,n in enumerate(t) for p,e in factors(n)]
def ceildiv(a,b):return -((-a)//b)
def interval(x,s,B):
    if s<0:return interval(-x,-s,B)
    return ceildiv(-B-x,s),(B-x)//s
def egcd(a,b):
    x,y,u,v=1,0,0,1
    while b:
        q,r=divmod(a,b);a,b=b,r;x,u=u,x-q*u;y,v=v,y-q*v
    return a,x,y
def verify(t,B,weights):
    w=dict(weights);cs=coords(t)
    assert len(weights)==len(w)==len(cs) and set(w)=={p for p,*_ in cs}
    assert all(type(u) is int and abs(u)<=B for u in w.values())
    D=[sum((n//p)*e*w[p] for p,e in factors(n)) for n in t]
    W=t[0]*D[1]-t[1]*D[0]
    assert D[0]+D[1]==D[2] and W
    return dict(weights=weights,d=D,W=W)
def upper(t):
    cs=coords(t)
    return min((max(abs(A),abs(C))//gcd(A,C) for j,(_,i,A,_) in enumerate(cs) for _,k,C,_ in cs[j+1:] if i!=k),default=None)
def exact(t,B):
    assert 0<=B and all(n>0 for n in t) and t[0]+t[1]==t[2] and gcd(t[0],t[1])==1
    cs=sorted(coords(t),key=lambda z:-abs(z[2]));nodes=0
    if len(cs)<2 or B==0:return None,nodes
    (p,_,A,P),(q,_,C,Q),*rest=cs
    g,e,f=egcd(abs(A),abs(C));e*=1 if A>0 else -1;f*=1 if C>0 else -1
    sx,sy=C//g,-A//g
    rg=[g]*(len(rest)+1);rs=[abs(A)+abs(C)]*(len(rest)+1)
    for i in range(len(rest)-1,-1,-1):
        rg[i]=gcd(rg[i+1],rest[i][2]);rs[i]=rs[i+1]+abs(rest[i][2])
    chosen=[]
    def rec(i,T,W):
        nonlocal nodes
        nodes+=1
        if abs(T)>B*rs[i] or T%rg[i]:return None
        if i==len(rest):
            x,y=e*(T//g),f*(T//g)
            l,h=interval(x,sx,B);l2,h2=interval(y,sy,B);lo,hi=max(l,l2),min(h,h2)
            if lo>hi:return None
            for k in (lo,hi):
                u,v=x+sx*k,y+sy*k
                if W+P*u+Q*v:
                    return verify(t,B,[(p,u),(q,v)]+[(r[0],v) for r,v in zip(rest,chosen)])
            return None
        p0,_,R,V=rest[i];m=rg[i+1];d=gcd(R,m)
        if T%d:return None
        step=m//d;residue=0 if step==1 else (pow(R//d,-1,step)*(T//d))%step
        L=B*rs[i+1]
        # |T-R*u| <= L, normalize negative R.
        if R>0: low,high=ceildiv(T-L,R),(T+L)//R
        else: low,high=ceildiv(-T-L,-R),(-T+L)//(-R)
        low,high=max(-B,low),min(B,high)
        for u in range(residue+step*ceildiv(low-residue,step),high+1,step):
            chosen.append(u);out=rec(i+1,T-R*u,W+V*u);chosen.pop()
            if out:return out
        return None
    out=rec(0,0,0)
    return out,nodes

def brute(t,B):
    cs=coords(t)
    return any(sum(x*c[2] for x,c in zip(u,cs))==0 and sum(x*c[3] for x,c in zip(u,cs))!=0 for u in product(range(-B,B+1),repeat=len(cs)))

def hits(N):
    rad=[1]*(N+1)
    for p in range(2,N+1):
        if rad[p]==1:
            for n in range(p,N+1,p):rad[n]*=p
    order=sorted((r,n) for n,r in enumerate(rad) if n)
    import bisect
    keys=[x[0] for x in order];out=set()
    for i,(rx,x) in enumerate(order):
        if rx**3>=N:break
        for ry,y in order[i+1:bisect.bisect_right(keys,math.isqrt((N-1)//rx))]:
            if gcd(x,y)!=1:continue
            for z in (x+y,abs(x-y)):
                if 1<=z<=N and (rad[z],z)>=(ry,y):
                    a,b,c=sorted((x,y,z))
                    if a<b and a+b==c and rx*ry*rad[z]<c:out.add((a,b,c))
    return sorted(out,key=lambda t:(t[2],t[0]))

def main():
    oracle=0
    for c in range(2,31):
        for a in range(1,c//2+1):
            if gcd(a,c)!=1:continue
            t=(a,c-a,c)
            for B in range(4):
                assert bool(exact(t,B)[0])==brute(t,B),(t,B)
                oracle+=1
    rows=[]
    for t in hits(10000):
        hi=upper(t);lo=1;nodes=0;calls=0
        def probe(B):
            nonlocal nodes,calls
            v,n=exact(t,B);nodes+=n;calls+=1;return v
        assert hi and probe(hi);U=hi
        while lo<hi:
            mid=(lo+hi)//2
            if probe(mid):hi=mid
            else:lo=mid+1
        cert=probe(lo);assert cert and not probe(lo-1)
        rows.append(dict(t=t,upper=U,min=lo,cert=cert,calls=calls,nodes=nodes))
    assert len(rows)==121
    return dict(oracle=oracle,rows=rows)
if __name__=='__main__':print(json.dumps(main(),indent=2))
