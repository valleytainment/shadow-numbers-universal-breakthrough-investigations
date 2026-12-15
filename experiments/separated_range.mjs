// Exact separated-range residue certificates. Node >=18. BigInt throughout mathematical tests.
const abs=x=>x<0n?-x:x;
const gcd=(x,y)=>{x=abs(x);y=abs(y);while(y)[x,y]=[y,x%y];return x};
const ceil=(x,y)=>(x+y-1n)/y;
const max=(...xs)=>xs.reduce((a,b)=>a>b?a:b);
const min=(...xs)=>xs.reduce((a,b)=>a<b?a:b);
function rootCeil(n,k){let a=0n,b=1n;while(b**k<n)b*=2n;while(a+1n<b){let m=(a+b)/2n;if(m**k>=n)b=m;else a=m}return n===0n?0n:b}
function fs(n){let r=[];for(let p=2n;p*p<=n;p++){let e=0n;while(n%p===0n){n/=p;e++}if(e)r.push([p,e])}if(n>1n)r.push([n,1n]);return r}
const M=n=>fs(n).reduce((s,[p,e])=>e%p===0n?s:s*p,1n);
const sum=xs=>xs.reduce((a,b)=>a+b,0n);
function data(t){
 const [a,b,c]=t.map(BigInt);if(a+b!==c||gcd(a,b)!==1n||a<1n||b<1n||c===2n)throw Error("invalid triple");
 const cs=[a,b,c].flatMap((n,i)=>fs(n).map(([p,e])=>({p,e,i,m:p/gcd(p,e),A:(i===2?-1n:1n)*(n/p)*e})));
 const g=cs.reduce((s,x)=>gcd(s,x.A),0n);return cs.map(x=>({...x,A:x.A/g}));
}
function analyze(t){
 const cs=data(t),S=sum(cs.map(x=>abs(x.A)));let best=null,pair=null,oldClosed=null,pivotChecks=0,betterSamePivot=0,worseSamePivot=0;
 for(let i=0;i<cs.length;i++)for(let j=i+1;j<cs.length;j++){
  if(cs[i].i===cs[j].i)continue;
  const a=cs[i],b=cs[j],other=cs.filter((_,k)=>k!==i&&k!==j);
  const U=abs(a.A)+abs(b.A),V=sum(other.map(x=>abs(x.A)*(x.m-1n))),H=other.reduce((s,x)=>s*x.m,1n);
  const B=max(rootCeil(2n*U,2n),rootCeil(2n*(V+1n),3n),ceil(2n*U,H),rootCeil(ceil(2n*(V+1n),H),2n));
  const widths=cs.map((x,k)=>k===i||k===j?B:min(B,x.m-1n));
  const Q=widths.reduce((s,x)=>s*(x+1n),1n),T=sum(widths.map((w,k)=>w*abs(cs[k].A)));
  if(Q<=T+1n)throw Error("invalid cardinality "+t);
  const old=max(rootCeil(S+1n,2n),ceil(S+1n,H));
  const pb=max(abs(a.A),abs(b.A))/gcd(a.A,b.A);
  if(pair===null||pb<pair)pair=pb;
  if(oldClosed===null||old<oldClosed)oldClosed=old;
  if(best===null||B<best.B)best={B,U,V,H,pivots:[a.p,b.p],Q,T};
  pivotChecks++;betterSamePivot+=Number(B<old);worseSamePivot+=Number(B>old);
 }
 if(!best||pair===null)throw Error("no pivots");
 return {t,pair,oldClosed,newClosed:best.B,bound:min(pair,best.B),oldPairClosed:min(pair,oldClosed),...best,pivotChecks,betterSamePivot,worseSamePivot};
}
function checkWitness(row){
 const [a,b,c]=row.t.map(BigInt),w=new Map(row.cert.weights.map(([p,u])=>[BigInt(p),BigInt(u)]));
 const ds=[a,b,c].map(n=>sum(fs(n).map(([p,e])=>n/p*e*(w.get(p)||0n))));
 const W=a*ds[1]-b*ds[0],Ms=[a,b,c].map(M),effective=Ms.reduce((s,x)=>s*x,1n);
 if(!W||ds[0]+ds[1]!==ds[2]||W!==BigInt(row.cert.W)||W%(a*b*c/effective))throw Error("witness effective divisibility");
 if(ds.some((v,i)=>v%([a,b,c][i]/Ms[i])))throw Error("block divisibility");
 if([...w.values()].some(x=>abs(x)>BigInt(row.min)))throw Error("norm violation");
 let oneUnit=[];
 if(a===1n)for(const [s,n] of [[b,c],[c,b]]){
  const f=fs(s);if(f.length!==1)continue;
  const [q,k]=f[0],d=n/M(n),lower=d/gcd(d,k);
  if(abs(w.get(q)||0n)<lower||BigInt(row.min)<lower)throw Error("one-unit lower bound violation");
  oneUnit.push({singleton:s,other:n,effectiveOther:M(n),lower});
 }
 return {t:row.t,effective,W,oneUnit};
}
function run(old,r9,r10){
 const archive=new Map([...r9.benchmarkRows,...r9.holdoutRows].map(r=>[r.t.join(),BigInt(r.bound)]));
 for(const r of [...r10.benchmarkRows,...r10.holdoutRows]){const k=r.t.join(),x=BigInt(r.B);archive.set(k,archive.has(k)?min(archive.get(k),x):x)}
 const small=[];for(let c=3;c<=100;c++)for(let a=1;a<=c/2;a++)if(gcd(BigInt(a),BigInt(c))===1n)small.push(analyze([a,c-a,c]));
 const benchmark=old.rows.map(r=>{const v=analyze(r.t);if(v.bound<BigInt(r.min))throw Error("minimum violation");return {...v,minimum:r.min,hybrid:archive.get(r.t.join()),audit:checkWitness(r)}});
 const consecutive=[];for(let n=1000;n<1200;n++){const t=[1,n,n+1];consecutive.push({...analyze(t),hybrid:archive.get(t.join())})}
 function summarize(rs){const h=rs.filter(x=>x.hybrid!==undefined);return {count:rs.length,pivotChecks:rs.reduce((s,r)=>s+r.pivotChecks,0),betterSamePivot:rs.reduce((s,r)=>s+r.betterSamePivot,0),worseSamePivot:rs.reduce((s,r)=>s+r.worseSamePivot,0),betterOldClosed:rs.filter(r=>r.bound<r.oldPairClosed).length,equalOldClosed:rs.filter(r=>r.bound===r.oldPairClosed).length,worseOldClosed:rs.filter(r=>r.bound>r.oldPairClosed).length,betterHybrid:h.filter(r=>r.bound<r.hybrid).length,equalHybrid:h.filter(r=>r.bound===r.hybrid).length,worseHybrid:h.filter(r=>r.bound>r.hybrid).length}}
 return {small:summarize(small),benchmark:summarize(benchmark),consecutive:summarize(consecutive),witnessChecks:benchmark.length,oneUnitChecks:benchmark.reduce((s,r)=>s+r.audit.oneUnit.length,0),benchmarkRows:benchmark,consecutiveRows:consecutive};
}
const stringify=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?v.toString():v,2);

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(stringify(run(read("../results/exact-round7.json"),read("../results/sparse-round9.json"),read("../results/residue-round10.json"))));
