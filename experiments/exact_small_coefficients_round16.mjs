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

const min=(a,b)=>a<b?a:b;
// Nonnegative bounded sum, with positive small coefficients and binary capacities.
// Return a reusable target-query function. Map keys are small BASE sums, never target size.
function boundedSmall(A,C){
 if(A.length!==C.length||A.some(x=>x<=0n)||C.some(x=>x<0n))throw Error("invalid input");
 const H=max(A),k=A.length,total=sum(A.map((x,i)=>x*C[i]));
 if(k===0)return {kind:"empty",states:1,query:T=>T===0n?[]:null};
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
  return {kind:"small",states,query:T=>T<0n||T>total?null:dp.get(T)?.r??null}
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
 return {kind:"compressed",states,query};
}
function fixed(b,T,B){
 const res=residues(b,T);if(!res)return {w:null,states:0};
 const {r,R}=res,L=b.cs.map((x,i)=>ceil(-B-r[i],x.m)),U=b.cs.map((x,i)=>floor(B-r[i],x.m));
 if(L.some((l,i)=>l>U[i]))return {w:null,states:0};
 const A=b.cs.map(x=>x.j),C=U.map((u,i)=>u-L[i]),s=boundedSmall(A,C),x=s.query(R-sum(A.map((a,i)=>a*L[i])));
 return {w:x===null?null:verify(b,T,x.map((v,i)=>r[i]+b.cs[i].m*(v+L[i])),B),states:s.states,kind:s.kind};
}
function oracle(A,C){let out=new Set([0n]);for(let i=0;i<A.length;i++){const z=new Set();for(const t of out)for(let j=0n;j<=C[i];j++)z.add(t+A[i]*j);out=z}return out}
function run16(large){
 let genericInstances=0,genericChecks=0,genericFeasible=0,maximumStates=0,compressed=0;
 function visit(A,C,k){
  if(A.length<k){for(let a=1n;a<=5n;a++)for(let c=0n;c<=4n;c++)visit([...A,a],[...C,c],k);return}
  genericInstances++;const o=oracle(A,C),s=boundedSmall(A,C);maximumStates=Math.max(maximumStates,s.states);compressed+=Number(s.kind==="compressed");
  const lim=sum(A.map((x,i)=>x*C[i]));
  for(let t=0n;t<=lim;t++){const w=s.query(t);genericChecks++;genericFeasible+=Number(w!==null);if((w!==null)!==o.has(t))throw Error("generic mismatch "+[A,C,t]);if(w!==null&&(sum(w.map((x,i)=>x*A[i]))!==t||w.some((x,i)=>x<0n||x>C[i])))throw Error("generic witness")}
 }
 for(let k=1;k<=3;k++)visit([],[],k);
 let blockChecks=0,blockFeasible=0,blockMaxStates=0;
 for(let n=2n;n<=300n;n++){
  const b=block(n);
  for(let B=0n;B<=3n;B++){
   const ref=oracle(b.cs.map(x=>x.A),b.cs.map(()=>2n*B)),lim=B*b.S;
   for(let T=-floor(lim,b.g)*b.g;T<=lim;T+=b.g){
    const z=fixed(b,T,B);blockChecks++;blockFeasible+=Number(z.w!==null);blockMaxStates=Math.max(blockMaxStates,z.states);
    if((z.w!==null)!==ref.has(T+lim))throw Error("block mismatch "+[n,T,B])
   }
  }
 }
 const progression=large.rows.map(x=>{
  const q=BigInt(x.q),n=q*q-1n,b=block(n,combine(factors(q-1n),factors(q+1n))),K=2n*q,L=b.g/gcd(b.g,K),T=K*L;
  if(L!==BigInt(x.min))throw Error("archive mismatch");
  const at=fixed(b,T,L),prev=fixed(b,T,L-1n);
  if(!at.w)throw Error("large witness absent");
  return {q,c:q*q,L,atL:at.w,blockTargetAtPredecessor:prev.w!==null,states:at.states,predecessorStates:prev.states};
 });
 const huge=10n**30n;
 const cases=[{A:[6n,10n,15n],C:[huge,huge,huge],w:[huge-1n,huge/2n,3n]},{A:[6n,10n,14n],C:[huge,huge,huge],w:[huge-1n,huge/2n,3n]},{A:[1n,5n,7n],C:[huge,2n,huge],w:[huge,2n,huge]}];
 const largeMultiplicity=cases.map(({A,C,w})=>{const s=boundedSmall(A,C),T=sum(A.map((a,i)=>a*w[i])),r=s.query(T);if(!r)throw Error("large case");const impossible=A.reduce(gcd,0n)>1n?T+1n:sum(A.map((a,i)=>a*C[i]))+1n;if(s.query(impossible)!==null)throw Error("impossible case");return {A,C,T,w:r,impossible,states:s.states}});
 return {genericInstances,genericChecks,genericFeasible,maximumStates,compressed,blockChecks,blockFeasible,blockMaxStates,progressionCount:progression.length,allProgressionExact:progression.every(x=>x.atL!==null),progressionBlockPredecessorFeasible:progression.filter(x=>x.blockTargetAtPredecessor).length,progression,largeMultiplicity};
}

import {readFileSync} from "node:fs";
const large=JSON.parse(readFileSync(new URL("../results/block-attainment-round13-supplement.json",import.meta.url),"utf8"));
console.log(JSON.stringify(run16(large),(_,v)=>typeof v==="bigint"?v.toString():v,2));
