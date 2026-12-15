// Exact for bounded c<=10000, B<=8. Node >=18, no dependencies.
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
function factors(n){
  const out=[];
  for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++}out.push([p,e])}
  if(n>1)out.push([n,1]);return out
}
function blocks(t){return t.map(n=>factors(n).map(([p,e])=>({p,k:n/p*e})))}
function values(block,B){
  let map=new Map([[0,[]]]);
  for(const {k} of block){
    let next=new Map();
    for(const [s,w] of map)for(let u=-B;u<=B;u++){
      const v=s+k*u;if(!next.has(v))next.set(v,[...w,u])
    }
    map=next
  }
  return map
}
function solve(t,B){
  const bs=blocks(t), ms=bs.map(b=>values(b,B)), signs=[1,1,-1];
  const [i,j,k]=[0,1,2].sort((i,j)=>ms[i].size-ms[j].size);
  for(const [x,wx] of ms[i])for(const [y,wy] of ms[j]){
    const z=-(signs[i]*x+signs[j]*y)*signs[k];
    if(!ms[k].has(z))continue;
    const d=[],w=[];d[i]=x;d[j]=y;d[k]=z;
    const W=t[0]*d[1]-t[1]*d[0];if(W===0)continue;
    w[i]=wx;w[j]=wy;w[k]=ms[k].get(z);
    return {d,W,weights:bs.flatMap((block,h)=>block.map(({p},l)=>[p,w[h][l]]))}
  }
  return null
}
function verify(t,B,cert){
  const weights=new Map(cert.weights),bs=blocks(t);
  if(weights.size!==bs.flat().length||bs.flat().some(({p})=>!weights.has(p))||cert.weights.some(([p,u])=>!Number.isInteger(u)||Math.abs(u)>B))throw Error("invalid weights");
  const d=bs.map(b=>b.reduce((s,{p,k})=>s+k*weights.get(p),0));
  if(d.some((x,i)=>x!==cert.d[i])||d[0]+d[1]!==d[2]||t[0]*d[1]-t[1]*d[0]!==cert.W||!cert.W)throw Error("invalid certificate")
}
function brute(t,B){
  const coords=blocks(t).flatMap((b,i)=>b.map(({k})=>[i,k]));
  let hit=false,degenerate=false;const d=[0,0,0];
  function visit(j,nonzero){
    if(j===coords.length){
      if(d[0]+d[1]===d[2]&&nonzero){
        if(t[0]*d[1]!==t[1]*d[0])hit=true;else degenerate=true
      }return
    }
    const [i,k]=coords[j];for(let u=-B;u<=B;u++){d[i]+=k*u;visit(j+1,nonzero||u!==0);d[i]-=k*u}
  }
  visit(0,false);return {hit,degenerate}
}

// Round 6: gcd-minor bound and interval/congruence relaxation.
const gcdAll=xs=>xs.reduce((g,x)=>gcd(g,Math.abs(x)),0);
const ceilDiv=(a,b)=>Math.floor((a+b-1)/b);
const mod=(a,m)=>((a%m)+m)%m;
function inverse(a,m){
  if(m===1)return 0;
  let r=a,s=m,x=1,y=0;
  while(s){const q=Math.floor(r/s);[r,s]=[s,r-q*s];[x,y]=[y,x-q*y]}
  if(r!==1)throw Error("not invertible");return mod(x,m)
}
function stats(t){
  const bs=blocks(t),g=bs.map(b=>gcdAll(b.map(({k})=>k))),s=bs.map(b=>b.reduce((v,{k})=>v+k,0));
  const [a,b,c]=t,[ga,gb,gc]=g,[sa,sb,sc]=s;
  const delta=gcdAll([c*ga*gb,b*ga*gc,a*gb*gc])/gcdAll(g);
  const K=Math.min(b*sa+a*sb,c*sa+a*sc,c*sb+b*sc);
  return {g,s,delta,K,lower:delta?Math.max(1,ceilDiv(delta,K)):null}
}
function relaxed(t,B,st=stats(t)){
  if(!st.delta||B===0)return false;
  const {g,s}=st,lim=s.map((x,i)=>g[i]?Math.floor(B*x/g[i])*g[i]:0);
  // Signed coordinates (D(a), D(b), -D(c)) sum to zero.
  const cnt=g.map((v,i)=>v?2*lim[i]/v+1:1);
  const [i,j,k]=[0,1,2].sort((i,j)=>cnt[i]-cnt[j]);
  const w=(x,y)=>{const d=[];d[i]=x;d[j]=y;d[k]=-x-y;return t[0]*d[1]-t[1]*d[0]};
  const step=g[i]||1;
  for(let x=-lim[i];x<=lim[i];x+=step){
    const lo=Math.max(-lim[j],-x-lim[k]),hi=Math.min(lim[j],-x+lim[k]);
    if(lo>hi)continue;
    if(!g[j]||!g[k]){
      const y=!g[j]?0:-x;
      if(y>=lo&&y<=hi&&(!g[j]||y%g[j]===0)&&(!g[k]||(-x-y)%g[k]===0)&&w(x,y))return true;
      continue
    }
    const d=gcd(g[j],g[k]);if(x%d)continue;
    const m=g[k]/d,period=g[j]*m;
    const residue=g[j]*mod((-x/d)*inverse(g[j]/d,m),m);
    const first=residue+Math.ceil((lo-residue)/period)*period;
    if(first<=hi&&w(x,first))return true;
    if(first+period<=hi&&w(x,first+period))return true
  }
  return false
}
function firstFeasible(lo,hi,fn){
  if(lo>hi||!fn(hi))return null;
  while(lo<hi){const m=Math.floor((lo+hi)/2);if(fn(m))hi=m;else lo=m+1}
  return lo
}
function run6(prior){
  let oracleComparisons=0,priorComparisons=0,relaxedFalsePos=0,zeroDelta=0;
  for(let c=2;c<=30;c++)for(let a=1;a<=c/2;a++)if(gcd(a,c)===1){
    const t=[a,c-a,c],st=stats(t);if(!st.delta)zeroDelta++;
    for(let B=0;B<=3;B++){
      const ref=brute(t,B).hit,r=relaxed(t,B,st);oracleComparisons++;
      if(ref&&(!r||B<st.lower))throw Error("false rejection "+t+" "+B);
      if(r&&!ref)relaxedFalsePos++
    }
  }
  const rows=[];let closedChecks=0,closedBeyond=0;
  for(const old of prior.rows){
    const t=old.t,st=stats(t);
    for(let B=0;B<=8;B++){
      const ref=Boolean(solve(t,B)),r=relaxed(t,B,st);
      const expected=old.min!==null&&B>=old.min;
      if(ref!==expected||ref&&(!r||B<st.lower))throw Error("prior mismatch "+t+" "+B);
      priorComparisons++
    }
    const L=firstFeasible(st.lower??33,32,B=>relaxed(t,B,st));
    const M=L===null?null:firstFeasible(L,32,B=>Boolean(solve(t,B)));
    let cert=M===null?null:solve(t,M);if(cert)verify(t,M,cert);
    let closed=null;
    if(t[0]===1&&factors(t[1]).length===1&&factors(t[2]).length===1){
      const [_,gb,gc]=st.g;closed=Math.max(gb,gc)/gcd(gb,gc);
      closedChecks++;
      if(closed>32)closedBeyond++;
      if((closed<=32?closed:null)!==M)throw Error("closed form mismatch "+t)
    }
    rows.push({t,...st,relaxedMin:L,exactMin:M,closed,cert})
  }
  const solved=rows.filter(r=>r.exactMin!==null);
  const summary={oracleComparisons,priorComparisons,relaxedFalsePos,zeroDelta,total:rows.length,
    exactSolved:solved.length,unresolved:rows.length-solved.length,
    resolvedAdditional:solved.filter(r=>r.exactMin>8).length,
    divisibilityExact:solved.filter(r=>r.lower===r.exactMin).length,
    relaxationExact:solved.filter(r=>r.relaxedMin===r.exactMin).length,
    relaxationStronger:rows.filter(r=>r.relaxedMin===null||r.relaxedMin>r.lower).length,
    relaxationRejectsAt32:rows.filter(r=>r.relaxedMin===null).length,
    closedChecks,closedBeyond,largestCertified:Math.max(...solved.map(r=>r.exactMin)),
    controls:rows.filter(r=>[[3,125,128],[1,80,81],[1,2400,2401]].some(t=>t.every((x,i)=>x===r.t[i]))),
    largestGaps:solved.slice().sort((a,b)=>(b.exactMin-b.relaxedMin)-(a.exactMin-a.relaxedMin)).slice(0,5).map(({t,lower,relaxedMin,exactMin})=>({t,lower,relaxedMin,exactMin}))};
  return {domain:{smallMaxC:30,smallMaxB:3,priorMaxB:8,extendedMaxB:32},summary,rows}
}

import {readFileSync} from "node:fs";
const prior=JSON.parse(readFileSync(new URL("../results/derivatives-round5.json",import.meta.url),"utf8"));
console.log(JSON.stringify(run6(prior),null,2));
