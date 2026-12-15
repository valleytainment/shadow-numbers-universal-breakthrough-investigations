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


function rootCeil(n,k){let l=0n,h=1n;while(h**k<n)h*=2n;while(l+1n<h){const m=(l+h)/2n;if(m**k>=n)h=m;else l=m}return n===0n?0n:h}
function logceil(n){let k=0n,x=1n;while(x<n){x*=2n;k++}return k}
function check20(t,f=null,known=null){
 t=t.map(BigInt);f=f??t.map(factors);
 if(t[0]+t[1]!==t[2]||gcd(t[0],t[1])!==1n||t[0]>t[1]||t[2]<3n)throw Error("invalid triple");
 const [a,b,c]=t,bs=[block(b,f[1]),block(c,f[2])],G=max(bs.map(x=>x.g)),L=logceil(c);
 const X=max([1n,rootCeil(ceil(c,G*G),3n)]),universal=8n*L*G*X;
 const piv=bs.map(x=>x.cs.reduce((u,v)=>u.m>=v.m?u:v)),H=bs[0].M*bs[1].M/(piv[0].m*piv[1].m);
 const two=(T,ws)=>({weights:bs.flatMap((x,i)=>x.cs.map((p,j)=>[p.p,ws[i][j]])),D:[0n,T,T]});
 const pair=(p,q)=>{
  const g=gcd(p.A,q.A),T=p.A*q.A/g;
  return two(T,[bs[0].cs.map(x=>x.p===p.p?q.A/g:0n),bs[1].cs.map(x=>x.p===q.p?p.A/g:0n)])
 };
 function witness(v,B){
  const w=new Map(v.weights),D=t.map((n,i)=>sum(f[i].map(([p,e])=>n/p*e*(w.get(p)||0n)))),W=a*D[1]-b*D[0],norm=max(v.weights.map(x=>abs(x[1])));
  if(!W||D[0]!==0n||D[1]!==D[2]||D.some((x,i)=>x!==v.D[i])||norm>B||known!==null&&norm<known)throw Error("invalid original witness "+t);
  return {...v,W,norm}
 }
 let regime,closed,w=null,Q=null,range=null,scanned=0,capped=false;
 const si=bs.findIndex(x=>x.P<=X);
 if(si>=0){
  regime="small-modulus";const oi=1-si,s=bs[si],o=bs[oi],p=o.cs.reduce((u,v)=>u.A<=v.A?u:v),T=lcm(s.g,p.A);
  const k=constructive(s,T),ws=[];ws[si]=k.w;ws[oi]=o.cs.map(x=>x.p===p.p?T/p.A:0n);
  closed=max([k.bound,T/p.A]);w=witness(two(T,ws),closed)
 }else if(H<X){
  regime="small-retained-product";w=pair(piv[0],piv[1]);closed=max(w.weights.map(x=>abs(x[1])));w=witness(w,closed)
 }else{
  regime="separated-box";const other=bs.flatMap((x,i)=>x.cs.filter(p=>p.p!==piv[i].p).map(p=>({...p,i})));
  const U=piv[0].A+piv[1].A,V=sum(other.map(p=>p.A*(p.m-1n)));
  closed=max([rootCeil(2n*U,2n),rootCeil(2n*(V+1n),3n),ceil(2n*U,H),rootCeil(ceil(2n*(V+1n),H),2n)]);
  const cs=bs.flatMap((x,i)=>x.cs.map(p=>({...p,i,width:p.p===piv[i].p?closed:min(closed,p.m-1n)})));
  Q=prod(cs.map(p=>p.width+1n));range=sum(cs.map(p=>p.A*p.width))+1n;
  if(Q<=range)throw Error("collision inequality");
  // Try the least common target and sparse pair before enumerating the residue box.
  const T=lcm(bs[0].g,bs[1].g),cw=bs.map(x=>constructive(x,T));
  const cv=two(T,cw.map(x=>x.w)),pv=pair(piv[0],piv[1]);
  const cn=max(cv.weights.map(x=>abs(x[1]))),pn=max(pv.weights.map(x=>abs(x[1])));
  if(cn<=closed)w=witness(cv,closed);
  else if(pn<=closed)w=witness(pv,closed);
  else{
   const seen=new Map(),u=Array(cs.length).fill(0n);let hit=null;
   function walk(j,s,d){
    if(hit||capped)return;
    if(j===cs.length){
     if(++scanned>200000){capped=true;return}
     const old=seen.get(s);
     if(old){
      const ww=u.map((v,i)=>v-old.u[i]),T=d-old.d;
      if(!T)throw Error("nontransverse collision");
      hit={weights:cs.map((p,i)=>[p.p,ww[i]]),D:[0n,T,T]};return
     }
     seen.set(s,{u:u.slice(),d});return
    }
    const p=cs[j];
    for(let v=0n;v<=p.width;v++){u[j]=v;walk(j+1,s+(p.i===0?1n:-1n)*p.A*v,d+(p.i===0?p.A*v:0n));if(hit||capped)return}
   }
   walk(0,0n,0n);
   if(hit)w=witness(hit,closed);else if(!capped)throw Error("no guaranteed collision")
  }
 }
 if(closed>universal||known!==null&&closed<known)throw Error("closed bound contradiction "+t);
 return {t,G,L,X,H,regime,closed,universal,Q,range,scanned,capped,squarefreeBC:f[1].every(x=>x[1]===1n)&&f[2].every(x=>x[1]===1n),known,w};
}
function brute20(t,B){
 const cs=t.flatMap((n,i)=>factors(n).map(([p,e])=>({i,A:n/p*e}))),d=[0n,0n,0n];
 function rec(j){if(j===cs.length)return d[0]+d[1]===d[2]&&t[0]*d[1]-t[1]*d[0]!==0n;
 const x=cs[j];for(let u=-B;u<=B;u++){d[x.i]+=u*x.A;const ok=rec(j+1);d[x.i]-=u*x.A;if(ok)return true}return false}
 return rec(0)
}
function run20(old,large){
 const known=new Map(old.rows.map(x=>[x.t.join(),BigInt(x.min)]));
 for(const x of large.rows){const q=BigInt(x.q);known.set([1n,q*q-1n,q*q].join(),BigInt(x.min))}
 const add=(t,f=null)=>check20(t,f,known.get(t.join())??null);
 const small=[];let oracleBoxes=0;
 for(let c=3n;c<=100n;c++)for(let a=1n;a<=c/2n;a++)if(gcd(a,c)===1n){
  const t=[a,c-a,c],r=add(t);small.push(r);
  if(c<=30n)for(let B=0n;B<=3n;B++){
   const ok=brute20(t,B);oracleBoxes++;
   if(!ok&&(r.closed<=B||r.w&&r.w.norm<=B))throw Error("brute lower contradiction")
  }
 }
 const benchmark=old.rows.map(x=>add(x.t.map(BigInt)));
 const consecutive=[];for(let n=1000n;n<1200n;n++)consecutive.push(add([1n,n,n+1n]));
 const progression=large.rows.map(x=>{const q=BigInt(x.q);return add([1n,q*q-1n,q*q],[[],combine(factors(q-1n),factors(q+1n)),[[q,2n]]])});
 const groups=[small,benchmark,consecutive,progression];
 function summary(rows){return {count:rows.length,regimes:Object.fromEntries(["small-modulus","small-retained-product","separated-box"].map(k=>[k,rows.filter(x=>x.regime===k).length])),witnesses:rows.filter(x=>x.w).length,caps:rows.filter(x=>x.capped).length,maxScanned:Math.max(...rows.map(x=>x.scanned)),squarefreeBC:rows.filter(x=>x.squarefreeBC).length,known:rows.filter(x=>x.known!==null).length,attains:rows.filter(x=>x.known!==null&&x.w&&x.w.norm===x.known).length}}
 const all=groups.flat();
 return {oracleBoxes,total:all.length,distinct:new Set(all.map(x=>x.t.join())).size,small:summary(small),benchmark:summary(benchmark),consecutive:summary(consecutive),progression:summary(progression),benchmarkRows:benchmark,consecutiveRows:consecutive,progressionRows:progression,smallRows:small.map(({t,G,X,regime,closed,universal,squarefreeBC,capped,w})=>({t,G,X,regime,closed,universal,squarefreeBC,capped,norm:w?.norm??null}))}
}

import {readFileSync} from "node:fs";
const read=p=>JSON.parse(readFileSync(new URL(p,import.meta.url),"utf8"));
console.log(JSON.stringify(run20(read("../results/exact-round7.json"),read("../results/block-attainment-round13-supplement.json")),(_,v)=>typeof v==="bigint"?v.toString():v,2));
