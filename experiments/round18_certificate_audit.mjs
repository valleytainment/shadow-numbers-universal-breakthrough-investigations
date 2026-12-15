const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function fs(n){let a=[];for(let p=2n;p*p<=n;p=p===2n?3n:p+2n){let e=0n;while(n%p===0n){n/=p;e++}if(e)a.push([p,e])}if(n>1n)a.push([n,1n]);return a}
function merge(a,b){const m=new Map();for(const [p,e] of [...a,...b])m.set(p,(m.get(p)||0n)+e);return [...m]}
function root(n){let lo=0n,hi=n;while(lo<hi){let m=(lo+hi)/2n;if(m*m>=n)hi=m;else lo=m+1n}return lo}
function factorsFor(t){if(t[2]<=10000n)return t.map(fs);const q=root(t[2]);if(t[0]!==1n||q*q!==t[2])throw Error("unexpected large row");return [[],merge(fs(q-1n),fs(q+1n)),[[q,2n]]]}
function check(t,w,norm,W,D){
 const f=factorsFor(t),m=new Map(w.map(x=>x.map(BigInt))),ps=new Set(f.flat().map(x=>x[0]));
 if(m.size!==w.length||[...m.keys()].some(p=>!ps.has(p)))throw Error("bad support");
 const d=t.map((n,i)=>f[i].reduce((s,[p,e])=>s+n/p*e*(m.get(p)||0n),0n));
 if(d[0]+d[1]!==d[2]||t[0]*d[1]-t[1]*d[0]!==BigInt(W)||!BigInt(W)||d.some((x,i)=>x!==BigInt(D[i]))||[...m.values()].reduce((s,u)=>abs(u)>s?abs(u):s,0n)!==BigInt(norm))throw Error("bad witness");
 return f
}
function run(s,p){
 let supportWitnesses=0,projectionWitnesses=0,projectionBoundChecks=0;
 for(const r of [...s.benchmarkRows,...s.consecutiveRows,...s.progressionRows]){
  const t=r.t.map(BigInt);
  for(const v of [r.full,r.best,r.bestClosed]){
   check(t,v.weights,v.norm,v.W,v.d);
   if(BigInt(v.norm)>BigInt(v.bound))throw Error("bad bound");
   supportWitnesses++;
  }
 }
 for(const r of [...p.benchmarkRows,...p.progressionRows]){
  if(r.capped)continue;
  const t=r.t.map(BigInt),w=r.witness,f=check(t,w.weights,w.norm,w.W,w.D);
  const B=BigInt(r.minimum),E=BigInt(r.error);
  if(BigInt(r.known)<B||BigInt(r.known)>BigInt(w.norm)||BigInt(w.norm)>B+E)throw Error("bad gap");
  for(let i=0;i<3;i++){
   const cs=f[i].map(([q,e])=>t[i]/q*e),g=cs.reduce(gcd,0n),S=cs.reduce((s,x)=>s+x,0n),D=BigInt(w.D[i]);
   if(g?D%g||abs(D)>B*S:D!==0n)throw Error("bad relaxed contribution");
   projectionBoundChecks++;
  }
  projectionWitnesses++;
 }
 return {supportWitnesses,projectionWitnesses,projectionBoundChecks}
}
import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(JSON.stringify(run(read("../results/selective-support-round18.json"),read("../results/small-prime-projection-round18.json")),null,2));
