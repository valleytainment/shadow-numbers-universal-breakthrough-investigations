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
function run(){
  let comparisons=0,smallTriples=0,degenerateControl=null;
  for(let c=2;c<=30;c++)for(let a=1;a<=c/2;a++)if(gcd(a,c)===1){
    const t=[a,c-a,c];smallTriples++;
    for(let B=0;B<=3;B++){
      const ref=brute(t,B),actual=solve(t,B);comparisons++;
      if(Boolean(actual)!==ref.hit)throw Error("oracle mismatch "+t+" B="+B);
      if(actual)verify(t,B,actual);
      if(!degenerateControl&&ref.degenerate&&!ref.hit)degenerateControl={t,B}
    }
  }
  const N=10000,r=Array(N+1).fill(1);
  for(let p=2;p<=N;p++)if(r[p]===1)for(let i=p;i<=N;i+=p)r[i]*=p;
  const hits=[];
  for(let c=2;c<=N;c++)for(let a=1;a<=c/2;a++){
    const b=c-a;if(r[a]*r[b]*r[c]<c&&gcd(a,b)===1)hits.push([a,b,c])
  }
  if(hits.length!==121)throw Error("baseline mismatch");
  const rows=[],histogram={};let unresolved=0;
  for(const t of hits){
    let cert=null,min=null;
    for(let B=1;B<=8;B++){cert=solve(t,B);if(cert){verify(t,B,cert);min=B;break}}
    if(min===null)unresolved++;else histogram[min]=(histogram[min]||0)+1;
    rows.push({t,min,cert})
  }
  const controls=[[3,125,128],[1,80,81],[1,2400,2401]].map(t=>rows.find(r=>r.t.every((x,i)=>x===t[i])));
  if(controls[0]?.min!==6)throw Error("control mismatch");
  return {domain:{smallMaxC:30,smallMaxB:3,abcMaxC:N,abcMaxB:8},smallTriples,comparisons,degenerateControl,abcHits:hits.length,certified:rows.length-unresolved,unresolved,histogram,controls,rows}
}
console.log(JSON.stringify(run(),null,2));
