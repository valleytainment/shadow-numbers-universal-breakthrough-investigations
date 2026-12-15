from math import gcd
from exact_diophantine import interval,egcd

def least(A,C,T):
    g,x,y=egcd(A,C)
    assert T%g==0
    x*=T//g;y*=T//g;s=C//g;v=-A//g
    def feasible(B):
        l,h=interval(x,s,B);l2,h2=interval(y,v,B)
        return max(l,l2)<=min(h,h2)
    lo,hi=0,max(abs(x),abs(y))
    while lo<hi:
        m=(lo+hi)//2
        if feasible(m):hi=m
        else:lo=m+1
    return lo

def main():
    checks=cases=0
    for a in range(1,21):
        for b in range(a,21):
            if gcd(a,b)!=1:continue
            for B in range(21):
                if 2*B<max(a,b)-1:continue
                S={a*u+b*v for u in range(-B,B+1) for v in range(-B,B+1)}
                C=B*(a+b)-(a-1)*(b-1)
                assert C>=0 and all(t in S for t in range(-C,C+1))
                checks+=2*C+1;cases+=1
    front=[];best=float('inf')
    for m in range(1,101):
        T=50000*m;B=max(least(3125,9375,T),least(23440,32,T))
        if B<best:front.append((m,T,B));best=B
    assert (cases,checks)==(1857,684827)
    assert front==[(1,50000,635),(2,100000,195),(7,350000,50)]
    print(dict(saturation_cases=cases,membership_checks=checks,pareto_frontier=front))
if __name__=='__main__':main()
