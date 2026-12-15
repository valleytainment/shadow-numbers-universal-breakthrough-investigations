// Exact block-lower-bound attainment certificates. Node >=18.
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const max=(...xs)=>xs.reduce((a,b)=>a>b?a:b);
const mod=(a,m)=>((a%m)+m)%m;
function inv(a,m){let r=mod(a,m),s=m,x=1n,y=0n;while(s){const q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y]}if(r!==1n)throw Error("not invertible");return mod(x,m)}
function prime(n){if(n<2n)return false;if(n%2n===0n)return n===2n;for(let d=3n;d*d<=n;d+=2n)if(n%d===0n)return false;return true}
function factor(n,cap=2000000){const a=[];let trials=0;for(let p=2n;p*p<=n;p=p===2n?3n:p+2n){if(++trials>cap)return null;let e=0n;while(n%p===0n){n/=p;e++}if(e)a.push([p,e])}if(n>1n)a.push([n,1n]);return a}
function combine(a,b){const m=new Map();for(const [p,e] of [...a,...b])m.set(p,(m.get(p)||0n)+e);return [...m].sort((a,b)=>a[0]<b[0]?-1:1)}
function solve(q,f){
 const n=q*q-1n,c=q*q,K=2n*q;
 if(!prime(q)||f.some(([p])=>!prime(p))||f.reduce((s,[p,e])=>s*p**e,1n)!==n)throw Error("invalid factorization");
 const cs=f.map(([p,e])=>({p,e,A:n/p*e})),g=cs.reduce((s,r)=>gcd(s,r.A),0n),L=g/gcd(g,K),T=K*L;
 let pair=null,best=null,pivots=0;
 for(const r of cs){const d=gcd(r.A,K),w=cs.map(x=>x.p===r.p?K/d:0n),uq=r.A/d,B=max(...w.map(abs),uq);if(!pair||B<pair.B)pair={B,w,uq,pivot:r.p}}
 for(const r of cs){
  if(r.e!==1n)continue;pivots++;
  const w=cs.map(x=>{
   if(x.p===r.p)return 0n;
   const pow=x.p**(x.e-1n),d=gcd(x.p,x.e),m=x.p/d;
   if(T%(pow*d))throw Error("bad forced divisor");
   if(m===1n)return 0n;
   const u=mod(T/(pow*d)*inv(x.A/(pow*d),m),m);
   return 2n*u>m?u-m:u
  });
  const sum=cs.reduce((s,x,i)=>s+x.A*w[i],0n),res=T-sum;
  if(res%r.A)throw Error("pivot division failed");
  w[cs.indexOf(r)]=res/r.A;
  const B=max(L,...w.map(abs));if(!best||B<best.B)best={B,w,uq:L,pivot:r.p}
 }
 function verify(x){if(!x)return;const d=cs.reduce((s,r,i)=>s+r.A*x.w[i],0n);if(d!==K*x.uq||!d||x.uq%L||x.B!==max(abs(x.uq),...x.w.map(abs))||x.B<L)throw Error("bad certificate")}
 verify(pair);verify(best);
 const chosen=best&&best.B<pair.B?best:pair;
 return {n,c,g,L,pivots,pairUpper:pair.B,balancedUpper:best?.B??null,upper:chosen.B,exact:chosen.B===L,witness:{weights:[...cs.map((r,i)=>[r.p,chosen.w[i]]),[q,chosen.uq]],W:K*chosen.uq},balancedWitness:best?{pivot:best.pivot,weights:[...cs.map((r,i)=>[r.p,best.w[i]]),[q,best.uq]],W:T}:null}
}
function run(old,prior){
 const archived=new Map(prior.rows.map(r=>[r.t.join(),r.min])),rows=[];
 const add=(base,k,q,f)=>{const r=solve(q,f),lower=BigInt(base)**BigInt(k-1);if(r.L<lower)throw Error("progression lower failed");const prev=archived.get([1n,r.n,r.c].join());if(prev!==undefined&&(BigInt(prev)<r.L||BigInt(prev)>r.upper||r.exact&&BigInt(prev)!==r.L))throw Error("archived minimum mismatch");rows.push({base,k,q,progressionLower:lower,...r,archivedMin:prev??null,status:"verified"})};
 for(const r of old.rows){if(r.status!=="verified")throw Error("missing prior");add(2,r.k,BigInt(r.q),r.factors.map(x=>x.map(BigInt)))}
 for(let k=2;k<=18;k++){
  const m=3n**BigInt(k);let q=null;
  for(let j=1;j<=10000;j++){const x=1n+BigInt(j)*m;if(prime(x)){q=x;break}}
  if(!q){rows.push({base:3,k,status:"prime cap"});continue}
  const a=factor(q-1n),b=factor(q+1n);if(!a||!b){rows.push({base:3,k,q,status:"factor cap"});continue}
  add(3,k,q,combine(a,b))
 }
 const v=rows.filter(r=>r.status==="verified");
 function summarize(base){const s=v.filter(r=>r.base===base);return {count:s.length,exact:s.filter(r=>r.exact).length,balancedAvailable:s.filter(r=>r.balancedUpper!==null).length,improvedPair:s.filter(r=>r.upper<r.pairUpper).length,overlap:s.filter(r=>r.archivedMin!==null).length,exactLargest:s.filter(r=>r.exact).reduce((a,b)=>!a||b.c>a.c?b:a,null)}}
 return {base2:summarize(2),base3:summarize(3),caps:rows.filter(r=>r.status!=="verified").length,total:v.length,exact:v.filter(r=>r.exact).length,rows}
}
const stringify=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?v.toString():v,2);

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(stringify(run(read("../results/prime-progression-round12.json"),read("../results/exact-round7.json"))));
