import bisect, json, math, platform, statistics, time

def radicals(N):
    r=[1]*(N+1)
    for p in range(2,N+1):
        if r[p]==1:
            for n in range(p,N+1,p): r[n]*=p
    return r

def partial(N,B=31):
    primes=[2,3,5,7,11,13,17,19,23,29,31]
    out=[1]*(N+1)
    for n in range(2,N+1):
        m=n
        for p in primes:
            if m%p==0:
                out[n]*=p
                while m%p==0: m//=p
        if m>1: out[n]*=37
    return out

def direct(N,r):
    hits=set(); checked=0
    for c in range(2,N+1):
        rc=r[c]
        for a in range(1,(c+1)//2):
            b=c-a; checked+=1
            if r[a]*r[b]*rc<c and math.gcd(a,b)==1: hits.add((a,b,c))
    return hits,checked

def filtered(N,r,lb):
    hits=set(); checked=0
    for c in range(2,N+1):
        rc=r[c]; lc=lb[c]
        for a in range(1,(c+1)//2):
            b=c-a; checked+=1
            if lb[a]*lb[b]*lc<c and r[a]*r[b]*rc<c and math.gcd(a,b)==1: hits.add((a,b,c))
    return hits,checked

def generate(N,r):
    order=sorted((r[n],n) for n in range(1,N+1)); keys=[t[0] for t in order]
    hits=set(); checked=0
    for i,(rx,x) in enumerate(order):
        if rx**3>=N: break
        end=bisect.bisect_right(keys,math.isqrt((N-1)//rx))
        for j in range(i+1,end):
            ry,y=order[j]; checked+=1
            if math.gcd(x,y)!=1: continue
            for z in (x+y,abs(x-y)):
                if not 1<=z<=N or (r[z],z)<(ry,y): continue
                a,b,c=sorted((x,y,z))
                if a<b and a+b==c and rx*ry*r[z]<c: hits.add((a,b,c))
    return hits,checked

def run():
    rows=[]
    for N in (1000,2000,5000,10000):
        r=radicals(N); lb=partial(N); reference=None; row={'N':N}
        for name,fn in [('direct',lambda:direct(N,r)),('partial',lambda:filtered(N,r,lb)),('generator',lambda:generate(N,r))]:
            times=[]
            for _ in range(3):
                t=time.perf_counter(); hits,checked=fn(); times.append(time.perf_counter()-t)
                if reference is None: reference=hits
                assert hits==reference,(N,name,hits^reference)
            row[name]={'median_seconds':round(statistics.median(times),6),'checked_pairs':checked,'hits':len(hits)}
        rows.append(row)
    return {'python':platform.python_version(),'platform':platform.platform(),'timing':'3 runs, median; radical and lower bound tables excluded, generator sorting included; distinct a<b; sequential fixed order','rows':rows}
if __name__=='__main__':print(json.dumps(run(),indent=2))
