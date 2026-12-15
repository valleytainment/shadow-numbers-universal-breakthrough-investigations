// Residue-injective pigeonhole certificates, exact cardinalities via BigInt.
const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a};
const gcdAll=xs=>xs.reduce(gcd,0);
const ceilDiv=(a,b)=>Math.floor((a+b-1)/b);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function factors(n){const out=[];for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++}out.push([p,e])}if(n>1)out.push([n,1]);return out}
function coordinates(t){
 if(t.length!==3||t.some(n=>!Number.isSafeInteger(n)||n<1||n>10000)||t[0]+t[1]!==t[2]||gcd(t[0],t[1])!==1)throw Error("invalid triple");
 const cs=t.flatMap((n,i)=>factors(n).map(([p,e])=>{const k=n/p*e;return {p,e,i,A:i===2?-k:k,W:i===0?-t[1]*k:i===1?t[0]*k:0,m:p/gcd(p,e)}}));
 const g=gcdAll(cs.map(c=>c.A));return cs.map(c=>({...c,A:c.A/g}))
}
function box(cs,i,j,B){
 const widths=cs.map((c,k)=>k===i||k===j?B:Math.min(B,c.m-1));
 const range=widths.reduce((s,v,k)=>s+v*Math.abs(cs[k].A),0);
 const count=widths.reduce((s,v)=>s*BigInt(v+1),1n);
 return {widths,range,count,valid:count>BigInt(range+1)}
}
function candidates(cs){
 const S=cs.reduce((s,c)=>s+Math.abs(c.A),0);
 let best=null,pair=null;
 for(let i=0;i<cs.length;i++)for(let j=i+1;j<cs.length;j++){
  if(cs[i].i===cs[j].i)continue;
  const g=gcd(cs[i].A,cs[j].A),w=cs.map((_,k)=>k===i?cs[j].A/g:k===j?-cs[i].A/g:0);
  const pb=Math.max(...w.map(Math.abs));if(!pair||pb<pair.B)pair={B:pb,w};
  const H=cs.reduce((s,c,k)=>k===i||k===j?s:s*c.m,1);
  if(!Number.isSafeInteger(H))throw Error("unsafe modulus product");
  const closed=Math.max(Math.ceil(Math.sqrt(S+1)),ceilDiv(S+1,H));
  if(!box(cs,i,j,closed).valid)throw Error("closed bound failed");
  let lo=1,hi=closed;
  while(lo<hi){const mid=Math.floor((lo+hi)/2);if(box(cs,i,j,mid).valid)hi=mid;else lo=mid+1}
  if(!box(cs,i,j,lo).valid||(lo>1&&box(cs,i,j,lo-1).valid))throw Error("boundary failed");
  if(!best||lo<best.B)best={B:lo,closed,i,j,H,S,...box(cs,i,j,lo)};
 }
 if(!best||!pair)throw Error("missing pivots");
 return {best,pair}
}
function collision(cs,widths,cap=200000){
 let map=new Map([[0,[]]]);
 for(let i=0;i<cs.length;i++){
  const next=new Map();
  for(const [s,old] of map)for(let v=0;v<=widths[i];v++){
   const y=s+v*cs[i].A,prior=next.get(y);
   if(prior!==undefined){const candidate=[...old,v],w=cs.map((_,j)=>j<=i?candidate[j]-prior[j]:0);
    if(!dot(w,cs.map(c=>c.W)))throw Error("residue injectivity failed");return {w,capped:false}}
   if(next.size>=cap)return {w:null,capped:true};
   next.set(y,[...old,v])
  }
  map=next
 }
 throw Error("pigeonhole collision absent")
}
function check(t,prior,old){
 const cs=coordinates(t),{best,pair}=candidates(cs);
 const selected=best.B<pair.B?"residue":"pair",B=Math.min(best.B,pair.B);
 const trial=selected==="pair"?{w:pair.w,capped:false}:collision(cs,best.widths);
 const w=trial.w;
 if(w&&(w.some(x=>!Number.isSafeInteger(x)||Math.abs(x)>B)||dot(w,cs.map(c=>c.A))!==0||!dot(w,cs.map(c=>c.W))))throw Error("invalid witness");
 if(prior!==undefined&&B<prior)throw Error("archived minimum violation");
 return {t,B,pair:pair.B,residue:best.B,closed:best.closed,H:best.H,S:best.S,pivots:[cs[best.i].p,cs[best.j].p],boxRange:best.range,boxCount:String(best.count),selected,capped:trial.capped,weights:w?cs.map((c,k)=>[c.p,w[k]]):null,W:w?dot(w,cs.map(c=>c.W)):null,prior:prior??null,round9:old??null}
}
function summarize(rows){
 const comp=rows.filter(r=>r.round9!==null);
 return {count:rows.length,residueBeatsPair:rows.filter(r=>r.residue<r.pair).length,strictlyBetterThanRound9:comp.filter(r=>r.B<r.round9).length,equalRound9:comp.filter(r=>r.B===r.round9).length,worseThanRound9:comp.filter(r=>r.B>r.round9).length,comparedRound9:comp.length,witnesses:rows.filter(r=>r.weights!==null).length,capped:rows.filter(r=>r.capped).length,largestBound:Math.max(...rows.map(r=>r.B)),bestVersusPair:rows.reduce((a,b)=>a.pair/a.B>=b.pair/b.B?a:b),bestVersusRound9:comp.length?comp.reduce((a,b)=>a.round9/a.B>=b.round9/b.B?a:b):null}
}
function run(prior,r9){
 const old=new Map([...r9.benchmarkRows,...r9.holdoutRows].map(r=>[r.t.join(),r.bound]));
 const small=[];for(let c=3;c<=100;c++)for(let a=1;a<=c/2;a++)if(gcd(a,c)===1)small.push(check([a,c-a,c]));
 const benchmark=prior.rows.map(r=>check(r.t,r.min,old.get(r.t.join())));
 const holdout=[];for(let n=1000;n<1200;n++){const t=[1,n,n+1];holdout.push(check(t,undefined,old.get(t.join())))}
 return {small:summarize(small),benchmark:summarize(benchmark),holdout:summarize(holdout),benchmarkRows:benchmark,holdoutRows:holdout}
}

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(JSON.stringify(run(read("../results/exact-round7.json"),read("../results/sparse-round9.json")),null,2));
