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
function oracle(b,B){let a=new Set([0n]);for(const x of b.cs){const z=new Set();for(const t of a)for(let u=-B;u<=B;u++)z.add(t+x.A*u);a=z}return a}
function run(progression,old){
 let comparisons=0,feasible=0,saturation=0,dp=0,constructiveChecks=0,blocks=0;
 for(let n=2n;n<=300n;n++){
  const b=block(n);blocks++;
  for(let B=0n;B<=3n;B++){
   const ref=oracle(b,B),lim=B*b.S;
   for(let T=-floor(lim,b.g)*b.g;T<=lim;T+=b.g){
    const r=intervalReduce(b,T,B);comparisons++;
    if(Boolean(r.u)!==ref.has(T))throw Error("oracle mismatch "+[n,B,T,r.kind]);
    feasible+=Number(Boolean(r.u));saturation+=Number(r.kind==="saturation");dp+=Number(r.kind==="dp");
   }
  }
  for(let j=-5n;j<=5n;j++){if(!constructive(b,b.g*j))throw Error("missing certificate");constructiveChecks++}
 }
 const large=progression.rows.map(x=>{
  const q=BigInt(x.q),n=q*q-1n,b=block(n,combine(factors(q-1n),factors(q+1n))),K=2n*q,L=b.g/gcd(b.g,K);
  if(L!==BigInt(x.min))throw Error("archive mismatch");
  const r=intervalReduce(b,K*L,L,false),c=constructive(b,K*L),w=r.u?[...b.cs.map((p,i)=>[p.p,r.u[i]]),[q,L]]:null;
  return {q,n,c:q*q,L,kind:r.kind,exactBySaturation:Boolean(w),w,constructiveNorm:max([L,c.norm]),constructiveBound:max([L,c.bound]),g:b.g,M:b.M,H:b.H,P:b.P};
 });
 const smallSingleton=[];
 for(const row of old.rows){
  const [a,b,c]=row.t.map(BigInt);if(a!==1n)continue;
  for(const [s,n] of [[b,c],[c,b]]){
   const f=factors(s);if(f.length!==1)continue;const [q,h]=f[0],K=h*s/q,bl=block(n),L=bl.g/gcd(bl.g,K);
   const B=BigInt(row.min),l=intervalReduce(bl,K*L,L),m=intervalReduce(bl,K*L,B);
   if(Boolean(l.u)!==(L===B))throw Error("lower attainment mismatch");
   const w=new Map(row.cert.weights.map(x=>x.map(BigInt)));verify(bl,K*w.get(q),bl.cs.map(x=>w.get(x.p)||0n),B);
   smallSingleton.push({t:row.t,q,h,n,L,min:B,atL:l.kind,attained:Boolean(l.u),fixedLeastWAtTrueMin:Boolean(m.u),fixedLeastWKind:m.kind});
  }
 }
 return {blocks,comparisons,feasible,saturation,dp,constructiveChecks,largeCount:large.length,largeExactBySaturation:large.filter(x=>x.exactBySaturation).length,largeUndecided:large.filter(x=>x.kind==="undecided").length,largeOther:large.filter(x=>!x.exactBySaturation&&x.kind!=="undecided").length,smallSingletonCount:smallSingleton.length,smallAttained:smallSingleton.filter(x=>x.attained).length,smallLeastWAtTrueMin:smallSingleton.filter(x=>x.fixedLeastWAtTrueMin).length,large,smallSingleton};
}

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(JSON.stringify(run(read("../results/block-attainment-round13-supplement.json"),read("../results/exact-round7.json")),(_,v)=>typeof v==="bigint"?v.toString():v,2));
