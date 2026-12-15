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

const dotI=(a,b)=>sum(a.map((v,i)=>v*b[i]));
const id=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n));
const lin=(a,b,s,t)=>a.map((v,i)=>s*v+t*b[i]);
function egcdSigned(a,b){
 let r=abs(a),s=abs(b),u=1n,v=0n,x=0n,y=1n;
 while(s){let q=r/s;[r,s]=[s,r-q*s];[u,x]=[x,u-q*x];[v,y]=[y,v-q*y]}
 return [r,a<0n?-u:u,b<0n?-v:v];
}
function determinant(columns){
 let a=columns.map((_,i)=>columns.map(x=>x[i])),sign=1n,previous=1n,n=a.length;
 if(!n)return 1n;
 for(let k=0;k<n-1;k++){
  if(!a[k][k]){let j=k+1;while(j<n&&!a[j][k])j++;if(j===n)return 0n;[a[k],a[j]]=[a[j],a[k]];sign=-sign}
  const p=a[k][k];
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){const q=a[i][j]*p-a[i][k]*a[k][j];if(q%previous)throw Error("nonexact determinant");a[i][j]=q/previous}
  for(let i=k+1;i<n;i++)a[i][k]=0n;
  previous=p;
 }
 return sign*a[n-1][n-1];
}
function kernelBasis(A){
 const d=A.length,U=id(d),v=A.slice();
 for(let j=1;j<d;j++){
  const a=v[0],b=v[j], [g,s,t]=egcdSigned(a,b);
  if(!g)continue;
  const x=U[0],y=U[j];U[0]=lin(x,y,s,t);U[j]=lin(x,y,-b/g,a/g);
  v[0]=g;v[j]=0n;
 }
 if(abs(determinant(U))!==1n||U.some((x,i)=>dotI(x,A)!==v[i])||v.slice(1).some(Boolean))throw Error("kernel basis invalid");
 return U.slice(1);
}
function F(n,d=1n){if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const addF=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const subF=(a,b)=>F(a[0]*b[1]-b[0]*a[1],a[1]*b[1]);
const mulF=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
const divF=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const cmpF=(a,b)=>a[0]*b[1]-b[0]*a[1];
const dotF=(a,b)=>a.reduce((s,v,i)=>addF(s,mulF(v,b[i])),F(0n));
function gso(B){
 const stars=[],sq=[],mu=[];
 for(let i=0;i<B.length;i++){
  let v=B[i].map(x=>F(x)),row=[];
  for(let j=0;j<i;j++){const q=divF(dotF(B[i].map(x=>F(x)),stars[j]),sq[j]);row.push(q);v=v.map((x,k)=>subF(x,mulF(q,stars[j][k])))}
  const s=dotF(v,v);if(s[0]<=0n)throw Error("dependent basis");
  stars.push(v);sq.push(s);mu.push(row);
 }
 return {sq,mu};
}
function lll(B0){
 const B=B0.map(v=>v.slice()),U=id(B.length);let k=1,swaps=0,reductions=0;
 while(k<B.length){
  let G=gso(B);
  for(let j=k-1;j>=0;j--){
   const [n,d]=G.mu[k][j],q=floor(2n*n+d,2n*d);
   if(q){B[k]=lin(B[k],B[j],1n,-q);U[k]=lin(U[k],U[j],1n,-q);reductions++;G=gso(B)}
  }
  const m=G.mu[k][k-1],rhs=mulF(subF(F(3n,4n),mulF(m,m)),G.sq[k-1]);
  if(cmpF(G.sq[k],rhs)>=0n)k++;
  else{[B[k],B[k-1]]=[B[k-1],B[k]];[U[k],U[k-1]]=[U[k-1],U[k]];swaps++;k=Math.max(1,k-1)}
 }
 const G=gso(B);
 if(abs(determinant(U))!==1n)throw Error("LLL determinant");
 for(let i=0;i<B.length;i++){
  for(let j=0;j<B[i].length;j++)if(B[i][j]!==sum(U[i].map((u,k)=>u*B0[k][j])))throw Error("LLL transform");
  for(let j=0;j<i;j++)if(2n*abs(G.mu[i][j][0])>G.mu[i][j][1])throw Error("size reduction");
  if(i&&cmpF(G.sq[i],mulF(subF(F(3n,4n),mulF(G.mu[i][i-1],G.mu[i][i-1])),G.sq[i-1]))<0n)throw Error("Lovasz");
 }
 return {B,G,swaps,reductions};
}
function ceilSqrtF(x){
 let lo=0n,hi=1n;while(hi*hi*x[1]<x[0])hi*=2n;
 while(lo<hi){const mid=floor(lo+hi,2n);if(mid*mid*x[1]>=x[0])hi=mid;else lo=mid+1n}return lo;
}
function lattice(p){
 const cs=p.bs.flatMap((b,i)=>b?b.cs.map(z=>({p:z.p,A:i===2?-z.A:z.A,V:i===0?-p.t[1]*z.A:i===1?p.t[0]*z.A:0n})):[]);
 const A=cs.map(x=>x.A),V=cs.map(x=>x.V),d=cs.length;
 const {B,G,swaps,reductions}=lll(kernelBasis(A));
 if(B.some(x=>dotI(x,A)!==0n))throw Error("LLL not additive");
 const first=B.findIndex(x=>dotI(x,V)!==0n);if(first<0)throw Error("no transverse basis vector");
 let chosen=B.filter(x=>dotI(x,V)!==0n).reduce((x,y)=>max(x.map(abs))<=max(y.map(abs))?x:y);
 let upper=max(chosen.map(abs)),W=dotI(chosen,V);
 if(W<0n){chosen=chosen.map(x=>-x);W=-W}
 const sq=G.sq.slice(first).reduce((x,y)=>cmpF(x,y)<=0n?x:y);
 const gsLower=ceilSqrtF(divF(sq,F(BigInt(d))));
 const lower=max([1n,ceil(p.delta,p.K),gsLower]);
 if(lower>upper||!W||W%p.delta)throw Error("certificate bounds");
 return {d,rank:B.length,upper,lower,gsLower,W,weights:cs.map((z,i)=>[z.p,chosen[i]]),factorSquared:BigInt(d)*2n**BigInt(B.length-1),swaps,reductions,first,basis:B,gramSchmidtSquares:G.sq};
}
function hybrid(p,l,cap=100000){
 let incumbent=l.upper,witness={W:l.W,weights:l.weights,B:l.upper},queries=0,m=1n;
 while(incumbent>l.lower&&m*p.delta<=p.K*(incumbent-1n)){
  if(queries>=cap)return {minimum:incumbent,exact:false,queries,witness};
  queries++;
  const v=exactW(p,m*p.delta,incumbent-1n);
  if(v){if(v.B>=incumbent)throw Error("no improvement");let lo=max([l.lower,ceil(m*p.delta,p.K)]),hi=v.B;while(lo<hi){const b=floor(lo+hi,2n);if(exactW(p,m*p.delta,b))hi=b;else lo=b+1n}const z=exactW(p,m*p.delta,lo);if(!z||z.B!==lo)throw Error("fixed target minimum");incumbent=z.B;witness=z;}
  m++;
 }
 return {minimum:incumbent,exact:true,queries,witness};
}
const serialize=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?v.toString():v);
function audit(p,known=null){
 const l=lattice(p),h=hybrid(p,l);
 if(known!==null){
  if(l.lower>known||l.upper<known||l.upper*l.upper>l.factorSquared*known*known||h.minimum<known||h.exact&&h.minimum!==known)throw Error("archive mismatch "+serialize({t:p.t,delta:p.delta,K:p.K,known,l,h}));
 }
 return {t:p.t,...l,...h,known};
}
function run17(prior,large){
 let boxes=0,degenerate=0,oracleTriples=0;const small=[];
 for(let c=2n;c<=30n;c++)for(let a=1n;a<=c/2n;a++){
  if(gcd(a,c)!==1n)continue;
  const t=[a,c-a,c];
  if(c===2n){for(let B=0n;B<=3n;B++){if(bruteW(t,B).size)throw Error("degenerate");boxes++;degenerate++}continue}
  oracleTriples++;
  const p=params(t),v=audit(p);
  for(let B=0n;B<=3n;B++){
   const exists=bruteW(t,B).size>0;boxes++;
   if(exists&&v.lower>B||!exists&&v.upper<=B||v.exact&&(v.minimum<=B)!==exists)throw Error("oracle mismatch "+t);
  }
  small.push(v);
 }
 const benchmark=prior.rows.map(x=>audit(params(x.t),BigInt(x.min)));
 const progression=large.rows.map(x=>{const q=BigInt(x.q),n=q*q-1n;return audit(params([1n,n,q*q],[null,combine(factors(q-1n),factors(q+1n)),[[q,2n]]]),BigInt(x.min))});
 const summary=xs=>{
  const ks=xs.filter(x=>x.known!==null);
  return {count:xs.length,exact:xs.filter(x=>x.exact).length,caps:xs.filter(x=>!x.exact).length,known:ks.length,LLLAttains:ks.filter(x=>x.upper===x.known).length,lowerAttains:ks.filter(x=>x.lower===x.known).length,LLLIntervalExact:xs.filter(x=>x.lower===x.upper).length,queries:xs.reduce((s,x)=>s+x.queries,0),maxQueries:Math.max(...xs.map(x=>x.queries)),largestRatio:ks.reduce((a,b)=>!a||b.upper*a.known>a.upper*b.known?b:a,null)};
 };
 return {boxes,degenerate,oracleTriples,small:summary(small),benchmark:summary(benchmark),progression:summary(progression),smallRows:small,benchmarkRows:benchmark,progressionRows:progression};
}

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(serialize(run17(read("../results/exact-round7.json"),read("../results/block-attainment-round13-supplement.json"))));
