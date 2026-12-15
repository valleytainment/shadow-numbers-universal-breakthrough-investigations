// Independent SPF sieve, exact integer convolution and diagnostic moments.
function run(N=100000){
 const spf=new Uint32Array(N+1);
 for(let p=2;p<=N;p++)if(!spf[p])for(let n=p;n<=N;n+=p)if(!spf[n])spf[n]=p;
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
 const F=Array(N+1).fill(0n),h=Array(N+1).fill(0n),G=Array(N+1).fill(0n);F[1]=h[1]=1n;G[1]=0n;
 let monotone=0,identity=0,direct=0,half=1,points=[],tails={10:0,100:0,1000:0};
 const local=(p,e)=>e===0?1n:BigInt(p)**BigInt(e%p===0?e:e-1);
 for(let n=2;n<=N;n++){
  let z=n,M=1n,d=0n,g=0n,prod=1n,conv=1n;
  while(z>1){
   const p=spf[z];let e=0;while(z%p===0){e++;z/=p}
   const pe=BigInt(p),ee=BigInt(e),v=local(p,e),prev=local(p,e-1);
   if(v<prev)throw Error("monotonicity");monotone++;
   M*=pe/gcd(pe,ee);d=gcd(d,ee/gcd(pe,ee));g=gcd(g,BigInt(n)/pe*ee);
   prod*=v;conv*=v-prev;
  }
  if(BigInt(n)/M!==prod||BigInt(n)%M)throw Error("effective deficiency");identity++;
  if(g!==prod*d)throw Error("gcd identity");direct++;
  F[n]=prod;h[n]=conv;G[n]=g;half+=Math.sqrt(Number(prod));
  for(const y of [10,100,1000])if(g>=BigInt(y))tails[y]++;
  if([100,1000,10000,100000].includes(n))points.push({X:n,halfMomentAverage:half/n});
 }
 const sums=Array(N+1).fill(0n);
 for(let d=1;d<=N;d++)if(h[d])for(let n=d;n<=N;n+=d)sums[n]+=h[d];
 for(let n=1;n<=N;n++)if(sums[n]!==F[n])throw Error("convolution mismatch "+n);
 return {N,monotonicityChecks:monotone,effectiveDeficiencyChecks:identity,gcdChecks:direct,integerConvolutionChecks:N,halfMomentDiagnostics:points,gcdTailCounts:tails};
}

console.log(JSON.stringify(run(),null,2));
