const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const N=1000,r=Array(N+1).fill(1),phi=Array.from({length:N+1},(_,i)=>i);let count=0,top=[];
for(let p=2;p<=N;p++)if(r[p]===1)for(let i=p;i<=N;i+=p)r[i]*=p;
for(let p=2;p<=N;p++)if(phi[p]===p)for(let i=p;i<=N;i+=p)phi[i]-=phi[i]/p;
for(let c=2;c<=N;c++)for(let a=1;a<=c/2;a++)if(gcd(a,c)===1){let b=c-a,R=r[a]*r[b]*r[c];count++;top.push({a,b,c,radical:R,quality:Math.log(c)/Math.log(R)})}
top.sort((a,b)=>b.quality-a.quality);
const totient_crosscheck=1+phi.slice(3).reduce((a,b)=>a+b,0)/2;
if(count!==totient_crosscheck||count!==152096)throw Error("count mismatch");
const result={limit:N,count,totient_crosscheck,top:top.slice(0,10)};
console.log(JSON.stringify(result,null,2));
