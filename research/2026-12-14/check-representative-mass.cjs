// Exact arithmetic for the parity decisions. The printed masses for sigma
// are illustrative double precision. Reciprocal signs use integer bounds.
'use strict';
const assert=require('node:assert/strict');
const N=23,unit=1n<<62n;
const p=1/Math.log2(3),sigma=-p*Math.log2(p)-(1-p)*Math.log2(1-p);
const make=x=>Array(N+2).fill(x);
const adds=make(0n),subs=make(0n),newN=make(0),lostN=make(0);
const count=make(0),first=make(0),critical=make(0),disagree=make(0);
for(let x=1;x<=2**N;x++){
  // For n>=1, 2^(n-1)<x<=2^n. Handle the initial representative x=1.
  const birth=x===1?0:32-Math.clz32(x-1);
  let t=x,m=1,time=N+1,real=N+1;
  for(let n=1;n<=N;n++){
    if(t%2){m*=3;t=(3*t+1)/2;}else t/=2;
    assert(Number.isSafeInteger(t)&&Number.isSafeInteger(m));
    if(time>N&&m<2**n)time=n;
    if(t<x){real=n;break;}
  }
  assert(real>=time);
  for(let n=Math.max(time,birth);n<real;n++)disagree[n]++;
  if(time<=birth)continue;
  const reciprocal=unit/BigInt(x),weight=x**(-sigma);
  adds[birth]+=reciprocal;newN[birth]++;
  subs[time]+=reciprocal;lostN[time]++;
  for(let n=birth;n<time;n++){
    if(!first[n])first[n]=x;
    count[n]++;critical[n]+=weight;
  }
}
let dp=[1n],approx=0n;
for(let n=0;n<=N;n++){
  if(n){
    const next=[];
    for(let j=0;j<=n;j++)
      next[j]=3n**BigInt(j)>2n**BigInt(n)?(dp[j-1]??0n)+(dp[j]??0n):0n;
    dp=next;
    assert.equal(count[n],count[n-1]+newN[n]-lostN[n]);
    assert(newN[n]<=count[n-1]);
  }
  assert.equal(BigInt(count[n]),dp.reduce((x,y)=>x+y));
  approx+=adds[n]-subs[n];
  const sign=adds[n]>subs[n]+BigInt(lostN[n])?'+':
             subs[n]>adds[n]+BigInt(newN[n])?'-':'?';
  console.log(n,count[n],first[n],critical[n].toFixed(7),
              (Number(approx)/Number(unit)).toFixed(7),sign,disagree[n]);
}
