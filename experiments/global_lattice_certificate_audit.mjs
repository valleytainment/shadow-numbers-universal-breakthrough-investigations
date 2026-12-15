// Separate audit of recorded witnesses and saturated kernel bases.
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n)}
function fs(n){let out=[];for(let p=2n;p*p<=n;p=p===2n?3n:p+2n){let e=0n;while(n%p===0n){e++;n/=p}if(e)out.push([p,e])}if(n>1n)out.push([n,1n]);return out}
function merge(a,b){let m=new Map();for(const [p,e] of [...a,...b])m.set(p,(m.get(p)||0n)+e);return [...m].sort((x,y)=>x[0]<y[0]?-1:1)}
function run(r){
 let bases=0,witnesses=0,gramChecks=0;
 const rows=[...r.smallRows,...r.benchmarkRows,...r.progressionRows];
 for(const row of rows){
  const t=row.t.map(BigInt),[a,b,c]=t;
  // Progression rows have c=q^2; factor c directly by exact integer square root via binary search.
  let f;
  if(c>10000n&&a===1n){
   let lo=1n,hi=c;while(lo<hi){const m=(lo+hi)/2n;if(m*m>=c)hi=m;else lo=m+1n}
   if(lo*lo!==c)throw Error("not square");f=[[],merge(fs(lo-1n),fs(lo+1n)),[[lo,2n]]]
  }else f=t.map(fs);
  const cs=f.flatMap((x,i)=>x.map(([p,e])=>[p,(i===2?-1n:1n)*t[i]/p*e,i===0?-b*t[i]/p*e:i===1?a*t[i]/p*e:0n]));
  const A=cs.map(x=>x[1]),V=cs.map(x=>x[2]),d=cs.length,g=A.reduce(gcd,0n),B=row.basis.map(x=>x.map(BigInt));
  if(B.length!==d-1||B.some(x=>dot(x,A)!==0n))throw Error("kernel rank");
  // All signed maximal minors equal +/- the primitive normal, hence the basis is saturated.
  const minors=A.map((_,i)=>(i%2?-1n:1n)*det(B.map(x=>x.filter((_,j)=>i!==j))));
  const sign=minors[0]===A[0]/g?1n:-1n;
  if(minors.some((x,i)=>x!==sign*A[i]/g))throw Error("not full kernel");
  let prev=1n;
  for(let j=0;j<B.length;j++){
   const sub=B.slice(0,j+1),D=det(sub.map(x=>sub.map(y=>dot(x,y)))),[n,den]=row.gramSchmidtSquares[j].map(BigInt);
   if(D<=0n||D*den!==prev*n)throw Error("Gram determinant mismatch");
   prev=D;gramChecks++;
  }
  for(const w of [{weights:row.weights,W:row.W,B:row.upper},row.witness]){
   const m=new Map(w.weights.map(x=>x.map(BigInt))),u=cs.map(x=>m.get(x[0])||0n);
   if(m.size!==cs.length||cs.some(x=>!m.has(x[0]))||dot(A,u)!==0n||dot(V,u)!==BigInt(w.W)||BigInt(w.W)<=0n||u.reduce((s,x)=>abs(x)>s?abs(x):s,0n)!==BigInt(w.B))throw Error("bad archived witness");
   witnesses++;
  }
  bases++;
 }
 return {bases,gramChecks,witnesses,distinct:new Set(rows.map(x=>x.t.join())).size};
}

import {readFileSync} from "node:fs";
const r=JSON.parse(readFileSync(new URL("../results/global-lattice-round17.json",import.meta.url),"utf8"));
console.log(JSON.stringify(run(r),null,2));
