// Reuses Round 14 fixed-target routines (blob 9fa153516e94502304f7dd9a1fa85d9e07975254).
// Round 14: fixed-target residue reduction, saturation, constructive bound.
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const sum=xs=>xs.reduce((a,b)=>a+b,0n),prod=xs=>xs.reduce((a,b)=>a*b,1n),max=xs=>xs.reduce((a,b)=>a>b?a:b,0n);
const mod=(a,m)=>((a%m)+m)%m;
function floor(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
const ceil=(a,b)=>-floor(-a,b);
function inv(a,m){let r=mod(a,m),s=m,x=1n,y=0n;while(s){const q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y]}if(r!==1n)throw Error("not invertible");return mod(x,m)}
function factors(n){let out=[];for(let p=2n;p*p<=n;p=p===2n?3n:p+2n){let e=0n;while(n%p===0n){n/=p;e++}if(e)out.push([p,e])}if(n>1n)out.push([n,1n]);return out}
function combine(a,b){const m=new Map();for(const [p,e] of [...a,...b])m.set(p,(m.get(p)||0n)+e);return [...m].sort((a,b)=>a[0]<b[0]?-1:1)}
function block(n,f=factors(n)){
 if(n<2n||!f.length||n%prod(f.map(([p,e])=>p**e)))throw Error("bad restricted block");
 const cs=f.map(([p,e])=>({p,e,A:n/p*e,m:p/gcd(p,e),h:e/gcd(p,e)}));
 const M=prod(cs.map(x=>x.m)),d=cs.reduce((s,x)=>gcd(s,x.h),0n),g=n/M*d;
 if(g!==cs.reduce((s,x)=>gcd(s,x.A),0n)||gcd(d,M)!==1n)throw Error("gcd identity");
 for(const x of cs){x.C=x.A/g;x.j=x.h/d;if(x.C!==M/x.m*x.j)throw Error("normalization")}
 return {n,cs,M,g,S:sum(cs.map(x=>x.A)),H:max(cs.map(x=>x.j)),P:max(cs.map(x=>x.m)),d};
}
function verify(b,T,u,B=null){
 if(u.length!==b.cs.length||sum(u.map((v,i)=>v*b.cs[i].A))!==T||B!==null&&max(u.map(abs))>B)throw Error("bad witness");return u;
}
function residues(b,T){
 if(T%b.g)return null;const t=T/b.g;
 const r=b.cs.map(x=>x.m===1n?0n:mod(t*inv(x.C,x.m),x.m));
 const v=t-sum(r.map((u,i)=>u*b.cs[i].C));
 if(v%b.M)throw Error("CRT residual");return {r,R:v/b.M,t};
}
function intervalReduce(b,T,B,allowDP=true){
 const res=residues(b,T);if(!res)return {kind:"divisibility",u:null};
 const {r,R}=res,rows=b.cs.map((x,i)=>({i,j:x.j,l:ceil(-B-r[i],x.m),h:floor(B-r[i],x.m)}));
 if(rows.some(x=>x.l>x.h))return {kind:"empty",u:null};
 const lo=sum(rows.map(x=>x.j*x.l)),hi=sum(rows.map(x=>x.j*x.h));
 if(R<lo||R>hi)return {kind:"range",u:null};
 const unit=rows.filter(x=>x.j===1n),other=rows.filter(x=>x.j!==1n),unitWidth=sum(unit.map(x=>x.h-x.l)),H=max(other.map(x=>x.j));
 let z=null,kind;
 if(unitWidth>=H-1n){
   let a=sum(unit.map(x=>x.l)),c=sum(unit.map(x=>x.h)),stages=[];
   for(const x of other){stages.push({x,a,c});a+=x.j*x.l;c+=x.j*x.h}
   if(a!==lo||c!==hi)throw Error("range disagreement");
   z=Array(rows.length).fill(0n);let rem=R;
   for(let k=stages.length-1;k>=0;k--){
     const {x,a,c}=stages[k],l=ceil(rem-c,x.j),h=floor(rem-a,x.j),v=l>x.l?l:x.l;
     if(v>x.h||v>h)throw Error("saturation reconstruction failed");
     z[x.i]=v;rem-=x.j*v;
   }
   let free=rem-sum(unit.map(x=>x.l));
   for(const x of unit){const add=free<x.h-x.l?free:x.h-x.l;z[x.i]=x.l+add;free-=add}
   if(free)throw Error("unit interval failed");kind="saturation";
 }else if(allowDP){
   let dp=new Map([[0n,[]]]);
   for(const x of rows){let next=new Map();for(const [s,w] of dp)for(let v=x.l;v<=x.h;v++){const y=s+x.j*v;if(!next.has(y))next.set(y,[...w,v])}dp=next}
   z=dp.get(R)||null;kind="dp";
 }else return {kind:"undecided",u:null};
 if(z===null)return {kind,u:null};
 return {kind,u:verify(b,T,z.map((v,i)=>r[i]+b.cs[i].m*v),B)};
}
function constructive(b,T){
 const res=residues(b,T);if(!res)return null;
 const u=res.r.map((r,i)=>{const m=b.cs[i].m,z=floor(2n*(T-b.S*r)+b.S*m,2n*b.S*m);return r+m*z});
 const residual=T-sum(u.map((v,i)=>v*b.cs[i].A));
 if(residual%(b.g*b.M))throw Error("rounding congruence");const R=residual/(b.g*b.M),H=b.H,pivot=b.cs.findIndex(x=>x.j===H);
 const target=mod(R,H),path=new Map([[0n,null]]),queue=[0n];
 for(let k=0;k<queue.length&&!path.has(target);k++)for(let i=0;i<b.cs.length;i++)if(i!==pivot)for(const s of [-1n,1n]){
   const r=queue[k],z=mod(r+s*b.cs[i].j,H);if(path.has(z))continue;path.set(z,{r,i,s});queue.push(z);
 }
 if(!path.has(target))throw Error("residue graph disconnected");
 const v=Array(b.cs.length).fill(0n);let r=target,steps=0n;
 while(r!==0n){const e=path.get(r);v[e.i]+=e.s;r=e.r;steps++}
 if(steps>H-1n)throw Error("path length");
 v[pivot]=(R-sum(v.map((z,i)=>z*b.cs[i].j)))/H;
 const w=u.map((x,i)=>x+b.cs[i].m*v[i]);verify(b,T,w);
 const norm=max(w.map(abs)),bound=ceil(2n*abs(T)+b.S*b.P*(2n*H+BigInt(b.cs.length)+1n),2n*b.S);
 if(norm>bound)throw Error("constructive upper failure");return {w,norm,bound,steps};
}

const min=(a,b)=>a<b?a:b;
const lcm=(a,b)=>a/gcd(a,b)*b;
function params(t,f=null){
 t=t.map(BigInt);
 if(t[0]+t[1]!==t[2]||gcd(t[0],t[1])!==1n||t[2]<3n)throw Error("invalid triple");
 const bs=t.map((n,i)=>n===1n?null:block(n,f?.[i]||factors(n)));
 const [a,b,c]=t,[ga,gb,gc]=bs.map(x=>x?.g??0n),[sa,sb,sc]=bs.map(x=>x?.S??0n);
 const delta=[c*ga*gb,b*ga*gc,a*gb*gc].reduce(gcd,0n)/[ga,gb,gc].reduce(gcd,0n);
 const K=[b*sa+a*sb,c*sa+a*sc,c*sb+b*sc].reduce(min);
 const active=bs.filter(Boolean),M=prod(active.map(x=>x.M)),E=prod(active.map(x=>x.d));
 if(!delta||!K||delta*M>a*b*c*E)throw Error("delta bound");
 const L=a===1n?0n:active.reduce((v,x)=>lcm(v,x.d),1n);
 const errorTwice=max(active.map(x=>x.P*(L+2n*x.H+BigInt(x.cs.length)+1n)));
 const paretoCountBound=1n+min(ceil(errorTwice,2n),floor(K*(ceil(errorTwice,2n)+1n),delta));
 return {t,bs,delta,K,M,E,L,errorTwice,paretoCountBound};
}
function merge(r,L,v,d){
 const h=gcd(L,d);if((v-r)%h)throw Error("inconsistent CRT");
 const m=d/h,z=m===1n?0n:mod((v-r)/h*inv(L/h,m),m);
 const N=L*m;return [mod(r+L*z,N),N];
}
function prox(p,W){
 const {t,bs,delta,K,L,errorTwice}=p,[a,b,c]=t;
 if(W<=0n||W%delta)throw Error("invalid target");
 const [sa,sb,sc]=bs.map(x=>x?.S??0n);
 let ds;
 if(a===1n)ds=[0n,W,W];
 else{
  const x0=mod(-W*inv(b,a),a),y0=(W+b*x0)/a,z0=x0+y0,base=[x0,y0,z0];
  let r=0n,l=1n;
  for(let i=0;i<3;i++){
   const g=bs[i].g,n=t[i],h=gcd(n,g),d=g/h;
   if(base[i]%h||d!==bs[i].d)throw Error("reduced congruence");
   const v=d===1n?0n:mod((-base[i]/h)*inv(n/h,d),d);
   [r,l]=merge(r,l,v,d)
  }
  if(l!==L)throw Error("period mismatch");
  // Real optimum x = left endpoint of the intersection at B=W/K.
  const candidates=[[-sa*W,K],[-a*sb*W-K*W,b*K],[-a*sc*W-K*W,c*K]];
  const [num,den]=candidates.reduce((u,v)=>u[0]*v[1]>=v[0]*u[1]?u:v);
  if(abs(num)*K>sa*W*den||abs(W*den+b*num)*K>a*sb*W*den||abs(W*den+c*num)*K>a*sc*W*den)throw Error("real optimum interval");
  const den2=a*den,num2=num-x0*den-r*den2;
  const z=floor(2n*num2+L*den2,2n*L*den2),lambda=r+L*z;
  if(2n*abs((x0+a*lambda)*den-num)>a*L*den)throw Error("rounding error");
  ds=base.map((v,i)=>v+t[i]*lambda)
 }
 if(ds[0]+ds[1]!==ds[2]||a*ds[1]-b*ds[0]!==W||ds.some((x,i)=>bs[i]?x%bs[i].g!==0n:x!==0n))throw Error("block targets wrong");
 const weights=[],norms=[];
 for(let i=0;i<3;i++)if(bs[i]){
  const x=constructive(bs[i],ds[i]);if(!x)throw Error("no block witness");
  norms.push(x.norm);for(let j=0;j<bs[i].cs.length;j++)weights.push([bs[i].cs[j].p,x.w[j]]);
 }
 const B=max(norms),lower=ceil(W,K),upper=ceil(2n*W+K*errorTwice,2n*K);
 if(B<lower||B>upper)throw Error("proximity bound");
 return {W,d:ds,B,lower,upper,weights};
}


function projection(t,f,threshold){
 const small=t.map((n,i)=>{const z=f[i].filter(([p,e])=>p/gcd(p,e)<=threshold);return z.length?block(n,z):null});
 const big=f.flatMap((fs,i)=>fs.filter(([p,e])=>p/gcd(p,e)>threshold).map(([p,e])=>({i,p,A:t[i]/p*e})));
 const E=max(small.filter(Boolean).map(b=>ceil(b.P*(2n*b.H+BigInt(b.cs.length)+1n),2n)));
 return {t,f,small,big,E,threshold};
}
function relaxed(p,B,cap=200000){
 const {t,small,big,E}=p,bigD=[0n,0n,0n],bigU=Array(big.length).fill(0n),sign=[1n,1n,-1n];
 const active=small.map((b,i)=>b?i:-1).filter(i=>i>=0);
 const lim=small.map(b=>b?floor(B*b.S,b.g)*b.g:0n);
 let scans=0,capped=false;
 function trySmall(){
  const target=-sum(bigD.map((x,i)=>sign[i]*x)),s=[0n,0n,0n];
  function finish(){
   const D=bigD.map((x,i)=>x+sign[i]*s[i]),W=t[0]*D[1]-t[1]*D[0];
   if(!W)return null;
   if(D[0]+D[1]!==D[2]||s.some((v,i)=>abs(v)>lim[i]||small[i]&&v%small[i].g))throw Error("bad projected target");
   const weights=big.map((x,i)=>[x.p,bigU[i]]);
   for(const i of active){
    const w=constructive(small[i],sign[i]*s[i]);
    if(!w)throw Error("missing projected witness");
    weights.push(...small[i].cs.map((x,j)=>[x.p,w.w[j]]));
   }
   const m=new Map(weights),actual=p.f.map((fs,i)=>sum(fs.map(([q,e])=>t[i]/q*e*(m.get(q)||0n))));
   const norm=max(weights.map(x=>abs(x[1])));
   if(actual.some((x,i)=>x!==D[i])||norm>B+E||m.size!==weights.length)throw Error("bad reconstructed projection");
   return {W,D,weights,norm,B,E,scans};
  }
  if(active.length===0)return target===0n?finish():null;
  if(active.length===1){
   const i=active[0];if(abs(target)>lim[i]||target%small[i].g)return null;
   s[i]=target;return finish();
  }
  const ids=active.slice().sort((i,j)=>lim[i]/small[i].g<lim[j]/small[j].g?-1:lim[i]/small[i].g>lim[j]/small[j].g?1:0);
  const j=ids[ids.length-2],k=ids[ids.length-1],gj=small[j].g,gk=small[k].g,g=gcd(gj,gk),m=gk/g,period=gj*m;
  function pair(R){
   if(R%g)return null;
   const lo=-lim[j]>R-lim[k]?-lim[j]:R-lim[k],hi=min(lim[j],R+lim[k]);
   if(lo>hi)return null;
   const residue=m===1n?0n:gj*mod(R/g*inv(gj/g,m),m);
   const y=residue+period*ceil(lo-residue,period);
   if(y>hi)return null;
   for(const v of [y,y+period]){
    if(v>hi)continue;s[j]=v;s[k]=R-v;
    const z=finish();if(z)return z;
   }
   return null;
  }
  if(ids.length===2)return pair(target);
  const i=ids[0],gi=small[i].g;
  // Magnitude order gives fast discovery on symmetric all-small problems.
  for(let h=0n;h<=lim[i];h+=gi)for(const v of h===0n?[0n]:[h,-h]){
   if(++scans>cap){capped=true;return null}
   s[i]=v;const z=pair(target-v);if(z)return z;
  }
  return null;
 }
 function walk(j){
  if(j===big.length)return trySmall();
  const x=big[j];
  for(let u=-B;u<=B;u++){
   bigU[j]=u;bigD[x.i]+=x.A*u;
   const w=walk(j+1);bigD[x.i]-=x.A*u;
   if(w||capped)return w;
  }
  return null;
 }
 const w=walk(0);return {w,capped,scans};
}
function brute(t,f,B){
 const cs=f.flatMap((fs,i)=>fs.map(([p,e])=>({i,A:t[i]/p*e}))),d=[0n,0n,0n];
 function rec(j){if(j===cs.length)return d[0]+d[1]===d[2]&&t[0]*d[1]-t[1]*d[0]!==0n;
  const x=cs[j];for(let u=-B;u<=B;u++){d[x.i]+=u*x.A;const z=rec(j+1);d[x.i]-=u*x.A;if(z)return true}return false}
 return rec(0)
}
function allSmall(t,f,known){
 const T=max(f.flat().map(([p,e])=>p/gcd(p,e))),p=projection(t,f,T);
 let lo=0n,hi=known,checks=0,maxScans=0;
 while(lo<hi){
  const mid=floor(lo+hi,2n),r=relaxed(p,mid);checks++;maxScans=Math.max(maxScans,r.scans);
  if(r.capped)return {t,known,capped:true,checks,maxScans};
  if(r.w)hi=mid;else lo=mid+1n;
 }
 const a=relaxed(p,lo),b=relaxed(p,lo-1n);
 if(a.capped||b.capped)return {t,known,capped:true,checks:checks+2,maxScans:Math.max(maxScans,a.scans,b.scans)};
 if(!a.w||b.w||lo>known||a.w.norm<known||known>lo+p.E)throw Error("all-small relaxation mismatch "+t);
 return {t,known,minimum:lo,upper:a.w.norm,error:p.E,checks:checks+2,maxScans:Math.max(maxScans,a.scans,b.scans),capped:false,witness:a.w};
}
function run(old,large){
 let boxes=0,checks=0,originalFeasible=0,relaxedFeasible=0,strictRelaxation=0,caps=0;
 for(let c=2n;c<=30n;c++)for(let a=1n;a<=c/2n;a++){
  if(gcd(a,c)!==1n)continue;
  const t=[a,c-a,c],f=t.map(factors),T=max(f.flat().map(([p,e])=>p/gcd(p,e))),thresholds=[...new Set([1n,2n,3n,5n,13n,T])];
  const ps=thresholds.map(T=>projection(t,f,T));
  for(let B=0n;B<=3n;B++){
   boxes++;const actual=brute(t,f,B);originalFeasible+=Number(actual);
   for(const p of ps){
    const r=relaxed(p,B);checks++;
    if(r.capped){caps++;continue}
    if(actual&&!r.w)throw Error("relaxation false negative "+[t,B,p.threshold]);
    if(r.w){relaxedFeasible++;strictRelaxation+=Number(!actual)}
   }
  }
 }
 const benchmark=old.rows.map(x=>{const t=x.t.map(BigInt);return allSmall(t,t.map(factors),BigInt(x.min))});
 const progression=large.rows.map(x=>{const q=BigInt(x.q),n=q*q-1n;return allSmall([1n,n,q*q],[[],combine(factors(q-1n),factors(q+1n)),[[q,2n]]],BigInt(x.min))});
 function summary(xs){const ok=xs.filter(x=>!x.capped);return {count:xs.length,exactRelaxed:ok.length,caps:xs.length-ok.length,relaxedAttains:ok.filter(x=>x.minimum===x.known).length,reconstructionAttains:ok.filter(x=>x.upper===x.known).length,maxScans:Math.max(...xs.map(x=>x.maxScans)),largestGap:ok.reduce((a,b)=>!a||b.known*a.minimum>a.known*b.minimum?b:a,null)}}
 return {boxes,checks,originalFeasible,relaxedFeasible,strictRelaxation,caps,benchmark:summary(benchmark),progression:summary(progression),benchmarkRows:benchmark,progressionRows:progression};
}

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(JSON.stringify(run(read("../results/exact-round7.json"),read("../results/block-attainment-round13-supplement.json")),(_,v)=>typeof v==="bigint"?v.toString():v,2));
