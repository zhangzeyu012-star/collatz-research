// Exact checks for the window argument. No logarithms in boundary decisions.
'use strict';
const assert=require('node:assert/strict');
const pow2=d=>1n<<BigInt(d);
function binom(k,d) {
  let z=1n;
  for(let j=1;j<=d;j++) z=z*BigInt(k+1-j)/BigInt(j);
  return z;
}
function count(k,A,reverse) {
  let prev=[1n], minD=0, three=1n;
  for(let i=1;i<=k;i++) {
    three*=3n;
    const t=BigInt(1+Math.min(i,k-i)), f=pow2(A)*t**4n;
    const next=Array(i+1).fill(0n);
    let left=reverse?f*pow2(i):f, right=reverse?three:pow2(i);
    for(let d=0;d<=i;d++) {
      if(left>=right) next[d]=(prev[d]??0n)+(prev[d-1]??0n);
      left*=reverse?2n:3n;
    }
    prev=next;
  }
  while(reverse?pow2(k+minD)<three:3n**BigInt(minD)<pow2(k)) minD++;
  assert(prev[minD]*BigInt(k)>=binom(k,minD));
  return prev;
}
// Recover words from independent integer dynamics in a full residue system.
function brute(k,A,reverse) {
  const hist=Array(k+1).fill(0n), seen=new Set();
  const mod=reverse?3**k:2**k;
  for(let j=1;j<=mod;j++) {
    let n=BigInt(reverse?2*j-1:j), d=0, bits=0, valid=true, alive=true;
    let num=1n,den=1n;
    for(let i=1;i<=k;i++) {
      let bit;
      if(reverse) {
        if(n%3n===0n) {valid=false;break;}
        bit=n%3n===1n?1:0;
        const x=(pow2(1+bit)*n-1n)/3n;
        assert.equal(x%2n,1n);
        assert.equal(3n*x+1n,pow2(1+bit)*n);
        n=x;num*=pow2(1+bit);den*=3n;
      } else {
        bit=Number(n%2n);
        n=bit?(3n*n+1n)/2n:n/2n;
        num*=bit?3n:1n;den*=2n;
      }
      bits=2*bits+bit;d+=bit;
      const t=BigInt(Math.min(1+i,1+k-i));
      if(num*pow2(A)*t*t*t*t<den) alive=false;
    }
    if(!valid) continue;
    assert(!seen.has(bits));seen.add(bits);
    if(alive) hist[d]++;
  }
  assert.equal(seen.size,2**k);
  return hist;
}
for(const reverse of [false,true]) {
  const limit=reverse?10:16;
  for(const A of [0,2,12]) {
    for(let k=1;k<=limit;k++) assert.deepEqual(count(k,A,reverse),brute(k,A,reverse));
  }
  console.log(reverse?'reverse S':'forward T','residue histograms:',3*limit,'passed');
  for(const k of [64,256,1024]) {
    const n=count(k,2,reverse).reduce((x,y)=>x+y);
    console.log({k,A:2,countDecimalDigits:n.toString().length,mod1e9p7:String(n%1000000007n)});
  }
}
// With A=12 the following inequalities suffice for all X >= 2^k.
for(let k=96;k<=4096;k++) {
  const t=BigInt(1+Math.floor(k/2));
  assert(4n**BigInt(k)>=3n**BigInt(k)*pow2(12)*t**4n);
  assert(pow2(k)>=pow2(22)*t**8n);
}
console.log('window inequalities: k=96..4096 passed');
