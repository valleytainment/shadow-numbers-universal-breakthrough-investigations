// Supplemental audit: verify lower-bound-attaining certificates, without brute force over huge boxes.
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a};
const abs=x=>x<0n?-x:x;
function factors(n){let r=[];for(let p=2n;p*p<=n;p=p===2n?3n:p+2n){let e=0n;while(n%p===0n){n/=p;e++}if(e)r.push([p,e])}if(n>1n)r.push([n,1n]);return r}
function verify(q,L,weights,W){
 const n=q*q-1n,f=factors(n),cs=f.map(([p,e])=>[p,n/p*e]),g=cs.reduce((s,[,v])=>gcd(s,v),0n);
 if(g/gcd(g,2n*q)!==L)throw Error("bad lower");
 const w=new Map(weights.map(([p,u])=>[BigInt(p),BigInt(u)]));
 if(w.size!==weights.length||[...w.keys()].some(p=>p!==q&&!f.some(([r])=>p===r)))throw Error("bad support");
 const B=[...w.values()].map(abs).reduce((a,b)=>a>b?a:b,0n),D=cs.reduce((s,[p,A])=>s+A*(w.get(p)||0n),0n);
 if(B!==L||!D||D!==2n*q*w.get(q)||D!==BigInt(W))throw Error("bad certificate");
 return {weights:[...w].map(z=>z.map(String)),W:String(D)}
}
function run(r,old){
 let supplemental=[],unique=new Map(),already=0;
 for(const x of r.rows){
  const q=BigInt(x.q),L=BigInt(x.L);
  let w=x.witness;
  if(!x.exact){
   const prior=old.rows.find(y=>y.t.join()===["1",x.n,x.c].join());
   if(prior&&BigInt(prior.min)===L){w=prior.cert;already++}
   else{
    const f=factors(q*q-1n);if(f.length!==3||f[2][1]!==1n)throw Error("unexpected supplemental case");
    const A=f.map(([p,e])=>(q*q-1n)/p*e),T=2n*q*L;
    let found=null;
    // Enumerate the explicitly fixed tiny box, choose the smallest infinity norm
    // on the first two weights, then absolute sum.
    for(let u=-25n;u<=25n;u++)for(let v=-25n;v<=25n;v++){
      const R=T-A[0]*u-A[1]*v;if(R%A[2])continue;const z=R/A[2];
      if([u,v,z].some(y=>abs(y)>L))continue;
      const score=1000n*(abs(u)>abs(v)?abs(u):abs(v))+abs(u)+abs(v);
      if(!found||score<found.score)found={score,weights:[[f[0][0],u],[f[1][0],v],[f[2][0],z],[q,L]],W:T};
    }
    if(!found)throw Error("no supplemental witness");w=found;
   }
   supplemental.push({base:x.base,k:x.k,q:x.q,L:x.L,certificate:verify(q,L,w.weights,w.W),source:prior?"Round 7 archived certificate":"post-preregistration tiny-box residue adjustment"});
  }
  const certificate=verify(q,L,w.weights,w.W);unique.set(x.q,{q:x.q,c:x.c,min:x.L,certificate});
 }
 return {totalEntries:r.rows.length,uniqueTriples:unique.size,exactEntries:r.rows.length,uniqueExact:unique.size,supplemental,archivedEntriesReused:already,rows:[...unique.values()]}
}

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(JSON.stringify(run(read("../results/block-attainment-round13.json"),read("../results/exact-round7.json")),null,2));
