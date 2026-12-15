// Round 9: exact sparse transverse certificates. Node >=18, integer-safe domain c<=10000.
const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a};
const gcdAll=xs=>xs.reduce(gcd,0);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function factors(n){const out=[];for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++}out.push([p,e])}if(n>1)out.push([n,1]);return out}
function coordinates(t){return t.flatMap((n,i)=>factors(n).map(([p,e])=>{const k=n/p*e;return {p,i,A:i===2?-k:k,W:i===0?-t[1]*k:i===1?t[0]*k:0}}))}
function cross(a,b){return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]}
function candidates(t){
  if(t.some(n=>!Number.isSafeInteger(n)||n<1||n>10000)||t[0]+t[1]!==t[2]||gcd(t[0],t[1])!==1)throw Error("invalid domain");
  const c=coordinates(t);let pair=null,triple=null;
  for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++){
    const x=c[i],y=c[j];
    if(x.i!==y.i){
      const g=gcd(x.A,y.A),weights=[y.A/g,-x.A/g],B=Math.max(...weights.map(Math.abs));
      if(!pair||B<pair.B)pair={B,coords:[x,y],weights};
    }
    for(let k=j+1;k<c.length;k++){
      const cs=[x,y,c[k]],A=cs.map(z=>z.A),W=cs.map(z=>z.W),v=cross(A,W),d=gcdAll(v);
      if(!d)continue;
      const L=Math.max(...v.map(z=>Math.abs(z/d))),S=A.reduce((s,z)=>s+Math.abs(z),0)/gcdAll(A);
      const B=Math.max(Math.ceil(Math.sqrt(2*(S+1))),Math.ceil(2*(S+1)/L));
      if(!((B+1)**3>(B*S+1)*(Math.floor(B/L)+1)))throw Error("pigeonhole bound");
      if(!triple||B<triple.B)triple={B,coords:cs,L,S};
    }
  }
  return {pair,triple}
}
function egcd(a,b){let x=1,y=0,u=0,v=1;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,u]=[u,x-q*u];[y,v]=[v,y-q*v]}return [a,x,y]}
function interval(x,s,B){if(s<0)return interval(-x,-s,B);return [Math.ceil((-B-x)/s),Math.floor((B-x)/s)]}
function witness3(cs,B){
  const [x,y,z]=cs,[g,e0,f0]=egcd(Math.abs(y.A),Math.abs(z.A)),e=e0*Math.sign(y.A),f=f0*Math.sign(z.A),sy=z.A/g,sz=-y.A/g;
  for(let u=-B;u<=B;u++){
    const T=-x.A*u;if(T%g)continue;
    const v=e*T/g,w=f*T/g,[l,h]=interval(v,sy,B),[l2,h2]=interval(w,sz,B),lo=Math.max(l,l2),hi=Math.min(h,h2);
    if(lo>hi)continue;
    for(const k of [lo,hi]){
      const weights=[u,v+sy*k,w+sz*k];
      if(dot(weights,cs.map(c=>c.W)))return weights;
    }
  }
  return null;
}
function check(t,prior){
  const {pair,triple}=candidates(t);
  if(!pair)throw Error("missing pair "+t);
  const selected=triple&&triple.B<pair.B?triple:pair,weights=selected.weights||witness3(selected.coords,selected.B);
  if(!weights||weights.some(u=>!Number.isSafeInteger(u)||Math.abs(u)>selected.B)||dot(weights,selected.coords.map(c=>c.A))!==0||!dot(weights,selected.coords.map(c=>c.W)))throw Error("invalid witness "+t);
  if(prior!==undefined&&selected.B<prior)throw Error("prior bound mismatch "+t);
  return {t,pair:pair.B,triple:triple?.B??null,bound:selected.B,prior:prior??null,selected: selected===pair?"pair":"triple",weights:selected.coords.map((c,i)=>[c.p,weights[i]]),W:dot(weights,selected.coords.map(c=>c.W)),L:triple?.L??null,S:triple?.S??null};
}
function summarize(rows){
 const improved=rows.filter(r=>r.selected==="triple");
 return {count:rows.length,threeCoordinateAvailable:rows.filter(r=>r.triple!==null).length,strictImprovements:improved.length,witnessFailures:0,largestImprovement:improved.length?improved.reduce((a,b)=>a.pair/a.bound>=b.pair/b.bound?a:b):null,largestBound:Math.max(...rows.map(r=>r.bound))};
}
function run(prior){
  const small=[];for(let c=3;c<=100;c++)for(let a=1;a<=c/2;a++)if(gcd(a,c)===1)small.push(check([a,c-a,c]));
  const benchmark=prior.rows.map(r=>check(r.t,r.min));
  const holdout=[];for(let n=1000;n<1200;n++)holdout.push(check([1,n,n+1]));
  return {small:summarize(small),benchmark:summarize(benchmark),holdout:summarize(holdout),benchmarkRows:benchmark,holdoutRows:holdout};
}

import {readFileSync} from "node:fs";
const prior=JSON.parse(readFileSync(new URL("../results/exact-round7.json",import.meta.url),"utf8"));
console.log(JSON.stringify(run(prior),null,2));
