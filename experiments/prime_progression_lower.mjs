// Round 12: exact prime-progression lower-bound family audit, Node >=18.
// All arithmetic (other than loop counters) is BigInt.
const abs=x=>x<0n?-x:x;
const gcd=(x,y)=>{x=abs(x);y=abs(y);while(y)[x,y]=[y,x%y];return x};
const max=(a,b)=>a>b?a:b;
function isPrime(n){
 if(n<2n)return false;
 if(n%2n===0n)return n===2n;
 for(let p=3n;p*p<=n;p+=2n)if(n%p===0n)return false;
 return true;
}
function factor(n,limit=2000000){
 let out=[],trials=0;
 for(let p=2n;p*p<=n;p=p===2n?3n:p+2n){
  if(++trials>limit)return null;
  let e=0n;while(n%p===0n){n/=p;e++}if(e)out.push([p,e]);
 }
 if(n>1n)out.push([n,1n]);return out;
}
function combine(a,b){
 const m=new Map();for(const [p,e] of [...a,...b])m.set(p,(m.get(p)||0n)+e);return [...m].sort((a,b)=>a[0]<b[0]?-1:1);
}
function run(prior){
 const old=new Map(prior.rows.map(r=>[r.t.join(),r]));
 const rows=[];let primeCaps=0,factorCaps=0,overlaps=0;
 for(let k=2;k<=32;k++){
  const m=2n**BigInt(k);let q=null,j=0;
  for(j=1;j<=10000;j++){let candidate=1n+BigInt(j)*m;if(isPrime(candidate)){q=candidate;break}}
  if(q===null){primeCaps++;rows.push({k,status:"prime cap"});continue}
  const c=q*q,n=c-1n;let v=0n,z=n;while(z%2n===0n){z/=2n;v++}
  if(q<=3n||n%2n!==0n||gcd(n,c)!==1n||v<BigInt(k+1)||z<=1n)throw Error("family invalid "+k);
  const pow2=2n**(v-2n),floor=2n**BigInt(k-1);
  if(pow2<floor)throw Error("2-adic lower bound invalid");
  const fa=factor(q-1n),fb=factor(q+1n);
  if(!fa||!fb){factorCaps++;rows.push({k,q,n,c,v,floor,pow2,status:"factor cap"});continue}
  const f=combine(fa,fb);
  if(f.reduce((a,[p,e])=>a*p**e,1n)!==n||f.some(([p])=>!isPrime(p)))throw Error("factorization invalid");
  const M=f.reduce((a,[p,e])=>a*(e%p===0n?1n:p),1n),d=n/M;
  const coeff=f.map(([p,e])=>[p,n/p*e]);
  const g=coeff.reduce((a,[,A])=>gcd(a,A),0n);
  const exactGcdLower=g/gcd(g,2n*q),effectiveLower=d/gcd(d,2n),strong2=2n**(v-1n+(v%2n===0n?1n:0n))/2n;
  if(g%d||exactGcdLower%effectiveLower||effectiveLower%strong2||strong2%pow2||pow2%floor)throw Error("divisibility chain failed "+k);
  // Construct nondegenerate two-coordinate witness using a single prime of n.
  let best=null;
  for(const [p,A] of coeff){const g0=gcd(A,2n*q),up=2n*q/g0,uq=A/g0,B=max(up,uq);if(best===null||B<best.B)best={p,up,uq,B,W:A*up}}
  if(best.W!==2n*q*best.uq||best.W===0n||best.B<exactGcdLower||best.uq%exactGcdLower)throw Error("invalid constructive witness");
  const archived=old.get([1n,n,c].join());if(archived){overlaps++;if(BigInt(archived.min)<exactGcdLower||BigInt(archived.min)>best.B)throw Error("archived min outside bounds")}
  rows.push({k,m,q,c,n,multiplier:j,v2:v,factors:f,effectiveRadical:M,blockGcd:g,progressionLower:floor,valuationLower:pow2,parityStrengthenedLower:strong2,effectiveLower,exactGcdLower,constructiveUpper:best.B,witness:{weights:[[best.p,best.up],[q,best.uq]],W:best.W},archivedMin:archived?.min??null,status:"verified"});
 }
 return {domain:{kMin:2,kMax:32,candidateCap:10000,trialDivisorCap:2000000},count:rows.length,primeCaps,factorCaps,overlaps,verified:rows.filter(r=>r.status==="verified").length,rows};
}
const stringify=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?v.toString():v,2);

import {readFileSync} from "node:fs";
const prior=JSON.parse(readFileSync(new URL("../results/exact-round7.json",import.meta.url),"utf8"));
console.log(stringify(run(prior)));
