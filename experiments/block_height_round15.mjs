// Reuses the Round 14 fixed-target routines (blob 9fa153516e94502304f7dd9a1fa85d9e07975254).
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
function solveTargets(t,bs,H,cap=200000){
 const active=bs.map((b,i)=>b?i:-1).filter(i=>i>=0);
 const lim=bs.map((b,i)=>b?floor(H*t[i],b.g)*b.g:0n);
 const W=d=>t[0]*d[1]-t[1]*d[0];
 // Signed block values sum to zero. Convert the last back to D(c).
 const finish=s=>{const d=[s[0],s[1],-s[2]];if(sum(s)!==0n||!W(d)||s.some((v,i)=>abs(v)>lim[i]||bs[i]&&v%bs[i].g))throw Error("invalid block witness");return {d,W:W(d)}};
 if(active.length===2){
  const [i,j]=active,g=bs[i].g*bs[j].g/gcd(bs[i].g,bs[j].g);
  const s=[0n,0n,0n];s[i]=g;s[j]=-g;return {...finish(s),scanned:1,capped:false};
 }
 const [i,j,k]=active.sort((i,j)=>lim[i]/bs[i].g<lim[j]/bs[j].g?-1:lim[i]/bs[i].g>lim[j]/bs[j].g?1:0);
 const gi=bs[i].g,gj=bs[j].g,gk=bs[k].g,g=gcd(gj,gk),m=gk/g,period=gj*m;
 // Search x in increasing magnitude; symmetry lets us search x>=0.
 let scanned=0;
 for(let x=0n;x<=lim[i];x+=gi){
  if(++scanned>cap)return {capped:true,scanned:cap};
  if(x%g)continue;
  const lo=-lim[j]>-x-lim[k]?-lim[j]:-x-lim[k],hi=min(lim[j],-x+lim[k]);
  if(lo>hi)continue;
  const residue=m===1n?0n:gj*mod((-x/g)*inv(gj/g,m),m);
  const y=residue+period*ceil(lo-residue,period);
  if(y>hi)continue;
  for(const v of [y,y+period]){
   if(v>hi)continue;
   const s=[0n,0n,0n];s[i]=x;s[j]=v;s[k]=-x-v;
   const d=[s[0],s[1],-s[2]];
   if(W(d))return {...finish(s),scanned,capped:false};
  }
 }
 throw Error("guaranteed target absent "+t);
}
function check15(t,f=null){
 t=t.map(BigInt);
 if(t[0]+t[1]!==t[2]||gcd(t[0],t[1])!==1n||t[2]<3n)throw Error("invalid triple");
 const bs=t.map((n,i)=>n===1n?null:block(n,f?.[i]||factors(n)));
 const active=bs.filter(Boolean),M=prod(active.map(b=>b.M)),E=prod(active.map(b=>b.d));
 const H=floor(6n*t[2]*E,M)+1n;
 const Q=prod(active.map(b=>floor(H*b.n,b.g)+1n)),range=2n*H*t[2]+1n;
 const limit=range*(active.length===3?H+1n:1n);
 if(Q<=limit)throw Error("counting inequality");
 const bound=max(active.map(b=>ceil(b.P*(2n*H+2n*b.H+BigInt(b.cs.length)+1n),2n)));
 const r=solveTargets(t,bs,H);
 if(r.capped)return {t,M,E,H,Q,limit,bound,capped:true,scanned:r.scanned};
 const weights=[],individual=[];
 for(let i=0;i<3;i++){
  if(!bs[i]){if(r.d[i])throw Error("unit derivative");continue;}
  const b=bs[i],w=constructive(b,r.d[i]);
  if(!w)throw Error("constructive failed");
  individual.push(w.norm);
  for(let j=0;j<b.cs.length;j++)weights.push([b.cs[j].p,w.w[j]]);
 }
 const norm=max(individual);
 if(norm>bound||!r.W)throw Error("norm bound failed");
 return {t,M,E,H,Q,limit,bound,norm,weights,W:r.W,d:r.d,capped:false,scanned:r.scanned,P:max(active.map(b=>b.P))};
}
function run15(old,r9,r10,large){
 const prior=new Map(old.rows.map(r=>[r.t.join(),BigInt(r.min)]));
 const hybrid=new Map([...r9.benchmarkRows,...r9.holdoutRows].map(r=>[r.t.join(),BigInt(r.bound)]));
 for(const r of [...r10.benchmarkRows,...r10.holdoutRows]){
  const k=r.t.join(),v=BigInt(r.B);hybrid.set(k,hybrid.has(k)?min(hybrid.get(k),v):v)
 }
 const add=(t,f=null)=>{
  const r=check15(t,f),k=t.join(),p=prior.get(k),h=hybrid.get(k);
  if(p!==undefined&&(r.bound<p||!r.capped&&r.norm<p))throw Error("archive minimum contradiction "+t);
  return {...r,prior:p??null,hybrid:h??null};
 };
 const small=[];for(let c=3;c<=100;c++)for(let a=1;a<=c/2;a++)if(gcd(BigInt(a),BigInt(c))===1n)small.push(add([a,c-a,c]));
 const benchmark=old.rows.map(r=>add(r.t));
 const consecutive=[];for(let n=1000;n<1200;n++)consecutive.push(add([1,n,n+1]));
 const progression=large.rows.map(x=>{
  const q=BigInt(x.q),n=q*q-1n,t=[1n,n,q*q],r=add(t,[null,combine(factors(q-1n),factors(q+1n)),[[q,2n]]]);
  const p=BigInt(x.min);if(r.bound<p||!r.capped&&r.norm<p)throw Error("progression minimum contradiction");
  return {...r,progressionMin:p};
 });
 function summary(rs){
  const ok=rs.filter(r=>!r.capped),h=rs.filter(r=>r.hybrid!==null),p=ok.filter(r=>r.prior!==null);
  return {count:rs.length,witnesses:ok.length,caps:rs.length-ok.length,
    comparedHybrid:h.length,closedBeatsHybrid:h.filter(r=>r.bound<r.hybrid).length,
    witnessBeatsHybrid:h.filter(r=>!r.capped&&r.norm<r.hybrid).length,
    witnessEqualsArchivedMin:p.filter(r=>r.norm===r.prior).length,
    largestScanned:Math.max(...rs.map(r=>r.scanned)),
    largestBound:max(rs.map(r=>r.bound)),
    bestHybrid:h.filter(r=>!r.capped).reduce((a,b)=>!a||a.hybrid*b.norm<b.hybrid*a.norm?b:a,null)};
 }
 const groups=[small,benchmark,consecutive,progression],keys=groups.flat().map(r=>r.t.join());
 return {small:summary(small),benchmark:summary(benchmark),consecutive:summary(consecutive),progression:summary(progression),total:keys.length,unique:new Set(keys).size,progressionAttains:progression.filter(r=>!r.capped&&r.norm===r.progressionMin).length,benchmarkRows:benchmark,consecutiveRows:consecutive,progressionRows:progression};
}

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(JSON.stringify(run15(read("../results/exact-round7.json"),read("../results/sparse-round9.json"),read("../results/residue-round10.json"),read("../results/block-attainment-round13-supplement.json")),(_,v)=>typeof v==="bigint"?v.toString():v,2));
