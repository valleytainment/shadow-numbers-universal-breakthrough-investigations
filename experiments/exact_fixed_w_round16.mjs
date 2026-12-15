// Reuses Round 14 fixed-target routines (blob 9fa153516e94502304f7dd9a1fa85d9e07975254).
// Round 14: fixed-target residue reduction, saturation, constructive bound.
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const sum=xs=>xs.reduce((a,b)=>a+b,0n),prod=xs=>xs.reduce((a,b)=>a*b,1n),max=xs=>xs.reduce((a,b)=>a>b?a:b,0n);
const mod=(a,m)=>((a%m)+m)%m;
function floor(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
const ceil=(a,b)=>-floor(-a,b);
function inv(a,m){let r=mod(a,m),s=m,x=1n,y=0n;while(s){const q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y]}if(r!==1n)throw Error("not invertible");return mod(x,m)}
function factors(n){let out=[];for(let p=2n;p*p<=n;p=p===2n?3n:p+2n){let e=0n;while(n%p===0n){n/=p;e++}if(e)out.push([p,e])}if(n>1n)out.push([n,1n]);return out}
function combine(a,b){const m=new Map();for(const [p,e] of [...a,...b])m.set(p,(m.get(p)||0n)+e);return [...m].sort((a,b)=>a[0]<b[0]?-1:1)}
function block(n,f=factors(n)){
 if(n<2n||prod(f.map(([p,e])=>p**e))!==n)throw Error("bad block");
 const cs=f.map(([p,e])=>({p,e,A:n/p*e,m:p/gcd(p,e),h:e/gcd(p,e)}));
 const M=prod(cs.map(x=>x.m)),d=cs.reduce((s,x)=>gcd(s,x.h),0n),g=n/M*d;
 if(g!==cs.reduce((s,x)=>gcd(s,x.A),0n)||gcd(d,M)!==1n)throw Error("gcd identity");
 for(const x of cs){x.C=x.A/g;x.j=x.h/d;if(x.C!==M/x.m*x.j)throw Error("normalization")}
 return {n,cs,M,g,S:sum(cs.map(x=>x.A)),H:max(cs.map(x=>x.j)),P:max(cs.map(x=>x.m)),d};
}
function verify(b,T,u,B=null){
 if(u.length!==b.cs.length||sum(u.map((v,i)=>v*b.cs[i].A))!==T||B!==null&&max(u.map(abs))>B)throw Error("bad witness");return u;
}
function residues(b,T){
 if(T%b.g)return null;const t=T/b.g;
 const r=b.cs.map(x=>x.m===1n?0n:mod(t*inv(x.C,x.m),x.m));
 const v=t-sum(r.map((u,i)=>u*b.cs[i].C));
 if(v%b.M)throw Error("CRT residual");return {r,R:v/b.M,t};
}
function intervalReduce(b,T,B,allowDP=true){
 const res=residues(b,T);if(!res)return {kind:"divisibility",u:null};
 const {r,R}=res,rows=b.cs.map((x,i)=>({i,j:x.j,l:ceil(-B-r[i],x.m),h:floor(B-r[i],x.m)}));
 if(rows.some(x=>x.l>x.h))return {kind:"empty",u:null};
 const lo=sum(rows.map(x=>x.j*x.l)),hi=sum(rows.map(x=>x.j*x.h));
 if(R<lo||R>hi)return {kind:"range",u:null};
 const unit=rows.filter(x=>x.j===1n),other=rows.filter(x=>x.j!==1n),unitWidth=sum(unit.map(x=>x.h-x.l)),H=max(other.map(x=>x.j));
 let z=null,kind;
 if(unitWidth>=H-1n){
   let a=sum(unit.map(x=>x.l)),c=sum(unit.map(x=>x.h)),stages=[];
   for(const x of other){stages.push({x,a,c});a+=x.j*x.l;c+=x.j*x.h}
   if(a!==lo||c!==hi)throw Error("range disagreement");
   z=Array(rows.length).fill(0n);let rem=R;
   for(let k=stages.length-1;k>=0;k--){
     const {x,a,c}=stages[k],l=ceil(rem-c,x.j),h=floor(rem-a,x.j),v=l>x.l?l:x.l;
     if(v>x.h||v>h)throw Error("saturation reconstruction failed");
     z[x.i]=v;rem-=x.j*v;
   }
   let free=rem-sum(unit.map(x=>x.l));
   for(const x of unit){const add=free<x.h-x.l?free:x.h-x.l;z[x.i]=x.l+add;free-=add}
   if(free)throw Error("unit interval failed");kind="saturation";
 }else if(allowDP){
   let dp=new Map([[0n,[]]]);
   for(const x of rows){let next=new Map();for(const [s,w] of dp)for(let v=x.l;v<=x.h;v++){const y=s+x.j*v;if(!next.has(y))next.set(y,[...w,v])}dp=next}
   z=dp.get(R)||null;kind="dp";
 }else return {kind:"undecided",u:null};
 if(z===null)return {kind,u:null};
 return {kind,u:verify(b,T,z.map((v,i)=>r[i]+b.cs[i].m*v),B)};
}
function constructive(b,T){
 const res=residues(b,T);if(!res)return null;
 const u=res.r.map((r,i)=>{const m=b.cs[i].m,z=floor(2n*(T-b.S*r)+b.S*m,2n*b.S*m);return r+m*z});
 const residual=T-sum(u.map((v,i)=>v*b.cs[i].A));
 if(residual%(b.g*b.M))throw Error("rounding congruence");const R=residual/(b.g*b.M),H=b.H,pivot=b.cs.findIndex(x=>x.j===H);
 const target=mod(R,H),path=new Map([[0n,null]]),queue=[0n];
 for(let k=0;k<queue.length&&!path.has(target);k++)for(let i=0;i<b.cs.length;i++)if(i!==pivot)for(const s of [-1n,1n]){
   const r=queue[k],z=mod(r+s*b.cs[i].j,H);if(path.has(z))continue;path.set(z,{r,i,s});queue.push(z);
 }
 if(!path.has(target))throw Error("residue graph disconnected");
 const v=Array(b.cs.length).fill(0n);let r=target,steps=0n;
 while(r!==0n){const e=path.get(r);v[e.i]+=e.s;r=e.r;steps++}
 if(steps>H-1n)throw Error("path length");
 v[pivot]=(R-sum(v.map((z,i)=>z*b.cs[i].j)))/H;
 const w=u.map((x,i)=>x+b.cs[i].m*v[i]);verify(b,T,w);
 const norm=max(w.map(abs)),bound=ceil(2n*abs(T)+b.S*b.P*(2n*H+BigInt(b.cs.length)+1n),2n*b.S);
 if(norm>bound)throw Error("constructive upper failure");return {w,norm,bound,steps};
}

const min=(a,b)=>a<b?a:b;
// Nonnegative bounded sum, with positive small coefficients and binary capacities.
// Return a reusable target-query function. Map keys are small BASE sums, never target size.
function boundedSmall(A,C){
 if(A.length!==C.length||A.some(x=>x<=0n)||C.some(x=>x<0n))throw Error("invalid input");
 const H=max(A),k=A.length,total=sum(A.map((x,i)=>x*C[i]));
 if(k===0)return {kind:"empty",states:1,pieces:[[0n,1n,0n]],query:T=>T===0n?[]:null};
 const pivot=C.findIndex(c=>c>=H-1n);
 let dp=new Map([[0n,{cap:0n,r:[]}]]);
 if(pivot<0){
  let states=1;
  for(let i=0;i<k;i++){
   const next=new Map();
   for(const [s,v] of dp)for(let r=0n;r<=C[i];r++){
    const z=s+A[i]*r;if(!next.has(z))next.set(z,{cap:0n,r:[...v.r,r]});
   }
   dp=next;states=Math.max(states,dp.size)
  }
  return {kind:"small",states,pieces:[...dp.keys()].map(s=>[s,1n,0n]),query:T=>T<0n||T>total?null:dp.get(T)?.r??null}
 }
 const p=A[pivot],ids=A.map((_,i)=>i).filter(i=>i!==pivot);
 const spec=ids.map(i=>{const g=gcd(A[i],p);return {i,step:p/g,weight:A[i]/g}});
 let states=1;
 for(const {i,step,weight} of spec){
  const next=new Map();
  for(const [s,v] of dp)for(let r=0n;r<=min(C[i],step-1n);r++){
   const z=s+A[i]*r,cap=v.cap+weight*floor(C[i]-r,step),prev=next.get(z);
   if(!prev||cap>prev.cap)next.set(z,{cap,r:[...v.r,r]})
  }
  dp=next;states=Math.max(states,dp.size)
 }
 function query(T){
  if(T<0n||T>total)return null;
  for(const [s,v] of dp){
   if(T<s||(T-s)%p)continue;
   let R=(T-s)/p;
   if(R>C[pivot]+v.cap)continue;
   // Quotient sum is a complete interval: pivot coefficient 1, cap>=H-1.
   const w=Array(k).fill(0n),stages=[];let end=C[pivot];
   for(let j=0;j<spec.length;j++){
    const {i,step,weight}=spec[j],r=v.r[j],lim=floor(C[i]-r,step);
    stages.push({i,step,weight,r,lim,end});end+=weight*lim
   }
   for(let j=stages.length-1;j>=0;j--){
    const {i,step,weight,r,lim,end}=stages[j];
    const z=ceil(R-end,weight)>0n?ceil(R-end,weight):0n;
    if(z>lim||z*weight>R)throw Error("reconstruction");
    w[i]=r+step*z;R-=weight*z
   }
   w[pivot]=R;
   if(w.some((x,i)=>x<0n||x>C[i])||sum(w.map((x,i)=>x*A[i]))!==T)throw Error("bad witness");
   return w
  }
  return null
 }
 return {kind:"compressed",states,pieces:[...dp].map(([s,v])=>[s,p,C[pivot]+v.cap]),query};
}
function fixed(b,T,B){
 const res=residues(b,T);if(!res)return {w:null,states:0};
 const {r,R}=res,L=b.cs.map((x,i)=>ceil(-B-r[i],x.m)),U=b.cs.map((x,i)=>floor(B-r[i],x.m));
 if(L.some((l,i)=>l>U[i]))return {w:null,states:0};
 const A=b.cs.map(x=>x.j),C=U.map((u,i)=>u-L[i]),s=boundedSmall(A,C),x=s.query(R-sum(A.map((a,i)=>a*L[i])));
 return {w:x===null?null:verify(b,T,x.map((v,i)=>r[i]+b.cs[i].m*(v+L[i])),B),states:s.states,kind:s.kind};
}
const lcm=(a,b)=>a/gcd(a,b)*b;
function params(t,f=null){
 t=t.map(BigInt);
 if(t[0]+t[1]!==t[2]||gcd(t[0],t[1])!==1n||t[2]<3n)throw Error("invalid triple");
 const bs=t.map((n,i)=>n===1n?null:block(n,f?.[i]||factors(n)));
 const [a,b,c]=t,[ga,gb,gc]=bs.map(x=>x?.g??0n),[sa,sb,sc]=bs.map(x=>x?.S??0n);
 const delta=[c*ga*gb,b*ga*gc,a*gb*gc].reduce(gcd,0n)/[ga,gb,gc].reduce(gcd,0n);
 const K=[b*sa+a*sb,c*sa+a*sc,c*sb+b*sc].reduce(min);
 const active=bs.filter(Boolean),M=prod(active.map(x=>x.M)),E=prod(active.map(x=>x.d));
 if(!delta||!K||delta*M>a*b*c*E)throw Error("delta bound");
 const L=a===1n?0n:active.reduce((v,x)=>lcm(v,x.d),1n);
 const errorTwice=max(active.map(x=>x.P*(L+2n*x.H+BigInt(x.cs.length)+1n)));
 const paretoCountBound=1n+min(ceil(errorTwice,2n),floor(K*(ceil(errorTwice,2n)+1n),delta));
 return {t,bs,delta,K,M,E,L,errorTwice,paretoCountBound};
}
function merge(r,L,v,d){
 const h=gcd(L,d);if((v-r)%h)throw Error("inconsistent CRT");
 const m=d/h,z=m===1n?0n:mod((v-r)/h*inv(L/h,m),m);
 const N=L*m;return [mod(r+L*z,N),N];
}
function prox(p,W){
 const {t,bs,delta,K,L,errorTwice}=p,[a,b,c]=t;
 if(W<=0n||W%delta)throw Error("invalid target");
 const [sa,sb,sc]=bs.map(x=>x?.S??0n);
 let ds;
 if(a===1n)ds=[0n,W,W];
 else{
  const x0=mod(-W*inv(b,a),a),y0=(W+b*x0)/a,z0=x0+y0,base=[x0,y0,z0];
  let r=0n,l=1n;
  for(let i=0;i<3;i++){
   const g=bs[i].g,n=t[i],h=gcd(n,g),d=g/h;
   if(base[i]%h||d!==bs[i].d)throw Error("reduced congruence");
   const v=d===1n?0n:mod((-base[i]/h)*inv(n/h,d),d);
   [r,l]=merge(r,l,v,d)
  }
  if(l!==L)throw Error("period mismatch");
  // Real optimum x = left endpoint of the intersection at B=W/K.
  const candidates=[[-sa*W,K],[-a*sb*W-K*W,b*K],[-a*sc*W-K*W,c*K]];
  const [num,den]=candidates.reduce((u,v)=>u[0]*v[1]>=v[0]*u[1]?u:v);
  if(abs(num)*K>sa*W*den||abs(W*den+b*num)*K>a*sb*W*den||abs(W*den+c*num)*K>a*sc*W*den)throw Error("real optimum interval");
  const den2=a*den,num2=num-x0*den-r*den2;
  const z=floor(2n*num2+L*den2,2n*L*den2),lambda=r+L*z;
  if(2n*abs((x0+a*lambda)*den-num)>a*L*den)throw Error("rounding error");
  ds=base.map((v,i)=>v+t[i]*lambda)
 }
 if(ds[0]+ds[1]!==ds[2]||a*ds[1]-b*ds[0]!==W||ds.some((x,i)=>bs[i]?x%bs[i].g!==0n:x!==0n))throw Error("block targets wrong");
 const weights=[],norms=[];
 for(let i=0;i<3;i++)if(bs[i]){
  const x=constructive(bs[i],ds[i]);if(!x)throw Error("no block witness");
  norms.push(x.norm);for(let j=0;j<bs[i].cs.length;j++)weights.push([bs[i].cs[j].p,x.w[j]]);
 }
 const B=max(norms),lower=ceil(W,K),upper=ceil(2n*W+K*errorTwice,2n*K);
 if(B<lower||B>upper)throw Error("proximity bound");
 return {W,d:ds,B,lower,upper,weights};
}

function baseLine(p,W){
 const {t,bs,L}=p,[a,b,c]=t;
 if(a===1n)return [0n,W,W];
 const x=mod(-W*inv(b,a),a),y=(W+b*x)/a,base=[x,y,x+y];
 let r=0n,l=1n;
 for(let i=0;i<3;i++){
  const b=bs[i],h=gcd(t[i],b.g),d=b.g/h;
  if(base[i]%h)throw Error("base incompatible");
  const v=d===1n?0n:mod((-base[i]/h)*inv(t[i]/h,d),d);
  [r,l]=merge(r,l,v,d);
 }
 if(l!==L)throw Error("line period");
 return base.map((x,i)=>x+t[i]*r);
}
function intersect(a,b){
 const lo=a.lo>b.lo?a.lo:b.lo,hi=min(a.hi,b.hi),h=gcd(a.m,b.m);
 if(lo>hi||(b.r-a.r)%h)return null;
 const [r,m]=merge(a.r,a.m,b.r,b.m),v=r+m*ceil(lo-r,m);
 if(v>hi)return null;
 return {lo,hi,r,m};
}
function pullback(b,T,step,B){
 const res=residues(b,T);if(!res)throw Error("unreachable base");
 const {r,R}=res,L=b.cs.map((x,i)=>ceil(-B-r[i],x.m)),U=b.cs.map((x,i)=>floor(B-r[i],x.m));
 if(L.some((l,i)=>l>U[i]))return {pieces:[],states:0};
 const A=b.cs.map(x=>x.j),C=U.map((u,i)=>u-L[i]),dp=boundedSmall(A,C),R0=R-sum(A.map((a,i)=>a*L[i]));
 const pieces=[];
 for(const [s,m,cap] of dp.pieces){
  const h=gcd(step,m),D=s-R0;
  if(D%h)continue;
  const mod0=m/h,r0=mod0===1n?0n:mod(D/h*inv(step/h,mod0),mod0);
  const lo=ceil(D,step),hi=floor(D+m*cap,step);
  if(lo>hi||r0+mod0*ceil(lo-r0,mod0)>hi)continue;
  pieces.push({lo,hi,r:r0,m:mod0})
 }
 return {pieces,states:dp.states};
}
function exactW(p,W,B){
 if(B<0n||W<=0n||W%p.delta||W>B*p.K)return null;
 const base=baseLine(p,W),{t,bs,L}=p;let ds=base,checks=0,states=0;
 if(t[0]!==1n){
  const lists=bs.map((b,i)=>pullback(b,base[i],L/b.d,B));
  states=lists.reduce((s,x)=>s+x.states,0);
  if(lists.some(x=>!x.pieces.length))return null;
  lists.sort((a,b)=>a.pieces.length-b.pieces.length);
  let found=null;
  outer:for(const a of lists[0].pieces)for(const b of lists[1].pieces){
   checks++;const z=intersect(a,b);if(!z)continue;
   for(const c of lists[2].pieces){checks++;const v=intersect(z,c);if(v){found=v.r+v.m*ceil(v.lo-v.r,v.m);break outer}}
  }
  if(found===null)return null;
  ds=base.map((x,i)=>x+t[i]*L*found);
 }
 const weights=[];
 for(let i=0;i<3;i++){
  const b=bs[i];if(!b){if(ds[i])throw Error("unit block");continue}
  const z=fixed(b,ds[i],B);if(!z.w){if(t[0]!==1n)throw Error("intersection false positive");return null}
  states+=z.states;weights.push(...b.cs.map((x,j)=>[x.p,z.w[j]]))
 }
 const norm=max(weights.map(x=>abs(x[1])));
 if(ds[0]+ds[1]!==ds[2]||t[0]*ds[1]-t[1]*ds[0]!==W||norm>B)throw Error("invalid exact W");
 return {W,B:norm,d:ds,weights,states,checks};
}
function bruteW(t,B){
 const cs=t.flatMap((n,i)=>factors(n).map(([p,e])=>({i,A:n/p*e}))),d=[0n,0n,0n],out=new Set();
 function rec(i){if(i===cs.length){if(d[0]+d[1]===d[2]){const W=t[0]*d[1]-t[1]*d[0];if(W>0n)out.add(W)}return}
  const {i:j,A}=cs[i];for(let u=-B;u<=B;u++){d[j]+=u*A;rec(i+1);d[j]-=u*A}
 }
 rec(0);return out;
}
function minimumW(p,W){
 let lo=ceil(W,p.K),hi=prox(p,W).B,calls=1;
 while(lo<hi){const m=floor(lo+hi,2n);calls++;if(exactW(p,W,m))hi=m;else lo=m+1n}
 const w=exactW(p,W,lo);if(!w||exactW(p,W,lo-1n))throw Error("minimum failure");
 return {...w,calls:calls+2}
}
function run16B(front,large){
 let smallBoxes=0,smallChecks=0,smallPositive=0,maxStates=0,maxIntersections=0;
 for(let c=2n;c<=30n;c++)for(let a=1n;a<=c/2n;a++){
  if(gcd(a,c)!==1n)continue;const t=[a,c-a,c];
  for(let B=0n;B<=3n;B++){
   smallBoxes++;const ref=bruteW(t,B);
   if(c===2n){if(ref.size)throw Error("degenerate");continue}
   const p=params(t);
   for(const W of ref)if(W%p.delta||W>B*p.K)throw Error("image/range");
   for(let W=p.delta;W<=B*p.K;W+=p.delta){
    const w=exactW(p,W,B);smallChecks++;smallPositive+=Number(w!==null);
    if((w!==null)!==ref.has(W))throw Error("small mismatch "+[t,B,W]);
    if(w){maxStates=Math.max(maxStates,w.states);maxIntersections=Math.max(maxIntersections,w.checks)}
   }
  }
 }
 let paretoChecks=0;
 const benchmark=front.rows.map(x=>{
  const p=params(x.t),rows=x.frontier.map(r=>{
   const W=BigInt(r.W),B=BigInt(r.B),w=exactW(p,W,B);
   if(!w||w.B!==B||exactW(p,W,B-1n))throw Error("Pareto mismatch "+x.t);
   paretoChecks++;maxStates=Math.max(maxStates,w.states);maxIntersections=Math.max(maxIntersections,w.checks);
   return w
  });return {t:x.t,rows}
 });
 const progression=large.rows.map(x=>{
  const q=BigInt(x.q),n=q*q-1n,p=params([1n,n,q*q],[null,combine(factors(q-1n),factors(q+1n)),[[q,2n]]]),B=BigInt(x.min);
  const w=exactW(p,p.delta,B);if(!w||w.B!==B||exactW(p,p.delta,B-1n))throw Error("progression minimum mismatch");
  const huge=minimumW(p,p.delta*10n**30n);
  maxStates=Math.max(maxStates,w.states,huge.states);
  return {q,c:q*q,least:w,huge};
 });
 return {smallBoxes,smallChecks,smallPositive,paretoChecks,progressionChecks:progression.length,hugeMinimumChecks:progression.length,maxStates,maxIntersections,benchmark,progression};
}

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(JSON.stringify(run16B(read("../results/pareto-round8.json"),read("../results/block-attainment-round13-supplement.json")),(_,v)=>typeof v==="bigint"?v.toString():v,2));
