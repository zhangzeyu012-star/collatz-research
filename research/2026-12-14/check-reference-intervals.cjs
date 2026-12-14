'use strict';
// node check-reference-intervals.cjs
const assert=require('node:assert/strict');
const abs=x=>x<0n?-x:x;
const max=(x,y)=>x>y?x:y;
const two=n=>1n<<BigInt(n),three=n=>3n**BigInt(n);
function trace(x,n){
  const X=[x],d=[0],C=[0n];
  for(let i=0;i<n;i++){
    const odd=Number(x&1n);
    x=odd?(3n*x+1n)/2n:x/2n;X.push(x);
    C.push(odd?3n*C[i]+two(i):C[i]); d.push(d[i]+odd);
  }
  return {X,d,C};
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
const stat={paths:0,segments:0,negative:0,zero:0,split:0,cross:0};
function check(x,n,intervals){
  const {X,d}=trace(x,n);
  const D=intervals.reduce((l,[a,b,p,q])=>l*q/gcd(l,q),1n);
  let z=D*x,h=0,sum=0n,Z=[],H=[];
  for(const [a,b,p,q] of intervals){
    assert(a>=h&&a<b&&b<=n&&q>0n&&q%2n===1n);
    const l=b-a,g=a-h,r=d[a]-d[h];
    const delta=q*X[a]-p;
    assert(delta!==0n&&delta%two(l)===0n);
    const y=p*(D/q),L=max(D,max(abs(y),abs(z)));
    const B=three(r)*z-two(g)*y+D*trace(X[h],g).C[g];
    // Clear 3^{d[n]} everywhere. This multiplies by an odd number.
    assert(abs(B)<=3n*L*two(g-r)*three(r));
    const term=B*two(h)*three(d[n]-d[a]);
    H.push(h);Z.push(term);sum+=term;
    assert.equal(sum,two(a)*three(d[n]-d[a])*(D*X[a]-y));
    z=y;
    for(let t=a;t<b;t++){
      assert.equal(z&1n,X[t]&1n);
      z=(z&1n)?(3n*z+D)/2n:z/2n;
    }
    assert(abs(z)+D<=two(l-d[b]+d[a])*(abs(y)+D)*three(d[b]-d[a]));
    assert((abs(z)+D)*two(d[b]-d[a])<=(abs(y)+D)*three(d[b]-d[a]));
    assert.equal(sum,two(b)*three(d[n]-d[b])*(D*X[b]-z));
    assert(sum!==0n);
    stat.segments++;if(y<0n)stat.negative++;
    h=b;
  }
  H.push(h);Z.push(-sum);
  const all=Z.map((v,i)=>i).filter(i=>Z[i]!==0n);
  stat.zero+=Z.length-all.length;
  let rem=all,parts=[];
  while(rem.length){
    let best;
    for(let j=1;j<(1<<rem.length);j++){
      const sub=rem.filter((k,i)=>j>>i&1);
      if(best&&sub.length>=best.length)continue;
      if(sub.reduce((v,i)=>v+Z[i],0n)===0n)best=sub;
    }
    assert(best&&best.length>=2);
    parts.push(best);rem=rem.filter(i=>!best.includes(i));
  }
  if(parts.length>1)stat.split++;
  if(parts.some((v,i)=>parts.some(w=>v[0]<w[0]&&w[0]<v.at(-1)&&v.at(-1)<w.at(-1))))stat.cross++;
  for(let j=0;j+1<H.length;j++)assert(parts.some(v=>v[0]<=j&&j<v.at(-1)));
  stat.paths++;
  return Z;
}
for(let j=1;j<=10000;j++){
  const x=BigInt(j),n=43,{X}=trace(x,n);
  const I=[[0,3],[5,9],[9,13],[17,24],[27,31],[35,42]].map(([a,b],i)=>{
    const q=BigInt(2*((i+j)%17)+1),m=two(b-a);
    const p=q*X[a]%m-m;
    return [a,b,p,q];
  });
  check(x,n,I);
}
console.log('negative references',stat);
// Real paths with deliberately chosen integer references giving nontrivial
// zero subsums. No claim that these particular reference numbers are small.
for(const w of [[2n,3n,1n],[1n,1n,2n],[4n,-2n,-6n]]){
  const x=27n,n=12,{X,d}=trace(x,n);
  const I=[[1,2],[4,7],[7,10]].map(([a,b],i)=>
    [a,b,X[a]-w[i]*two(10-a)*three(d[a]),1n]);
  const Z=check(x,n,I);
  console.log('normalized terms',Z.map(u=>Number(u/(two(10)*three(d[n])))));
}
assert(stat.cross>=2&&stat.zero>0);
console.log(stat);
// Verify a finite sample of the prefix-copy construction. No assumption that
// these words belong to an infinite integer orbit.
let w='11110'.repeat(100), rounds=0, copied=0;
const nMax=200000;
while(w.length<nMax){
  const n=w.length;
  // floor sqrt(log2 log2 n) >= j iff n >= 2^(2^(j^2)).
  const g=n>=65536?3:2;
  const l=5*Math.floor(n/(20*g));
  assert(l>=n/(8*g)&&l<=n/4);
  w+=w.slice(0,l);copied+=l;
  assert.equal(w.slice(n),w.slice(0,l));
  for(let i=1;i*i<=n;i++)w+=(i+rounds)%3?'11110':'11111';
  rounds++;
}
let d=0;
for(let j=0;j<w.length;j++){d+=Number(w[j]);assert(5*d>=4*(j+1))}
assert(three(16)>two(25));
console.log({length:w.length,rounds,copied,free:w.length-copied});
