'use strict';
const assert = require('node:assert/strict');
const ln=Math.log, kappa=ln(2)-ln(3)/2;
const T=x=>x%2?(3*x+1)/2:x/2;
const add=(map,y,w)=>map.set(y,(map.get(y)||0)+w);
function choose(n,k){
  if(k<0||k>n)return 0n;
  let a=1n;
  for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);
  return a;
}
// Enumerate blocks ending at an odd state. The leading run of i halves
// contributes i+1 to the reference sum of geometric variables.
let words=0;
for(let r=1;r<=16;r++){
  const D=2**(r+1),counts=Array(r+1).fill(0);
  for(let x=1;x<=D;x++){
    let y=x,b=0,c=0;
    for(let j=0;j<r;j++){
      if(y%2){b++;c=3*c+2**j;}
      y=T(y);
    }
    assert.equal(y*2**r,x*3**b+c);
    if(!b||y%2===0)continue;
    let z=x+D;
    for(let j=0;j<r;j++)z=T(z);
    assert.equal(z-y,2*3**b);
    counts[b]++;words++;
  }
  for(let b=1;b<=r;b++)assert.equal(BigInt(counts[b]),choose(r,b));
}
console.log('odd block words',words);
// Two adjoining ternary rescalings have disjoint source and image intervals.
for(let h=-100;h<=100;h++){
  const j=Math.floor(h*ln(2)/ln(3));
  const a=3n**BigInt(Math.max(j,0))*2n**BigInt(Math.max(-h,0));
  const b=3n**BigInt(Math.max(-j,0))*2n**BigInt(Math.max(h,0));
  assert(a<=b && b<3n*a);
  // Internal cut b/a. The right interval is mapped to [1,3a/b);
  // the left interval is mapped to [3a/b,3).
  for(let n=100;n<300;n++){
    const u=BigInt(n),m=100n;
    const hits=d=>d*u>=m*b && d*u<3n*m*b;
    const onImage=d=>u*b>=m*d && u*b<3n*m*d;
    assert.equal(Number(hits(a))+Number(hits(3n*a)),1);
    assert.equal(Number(onImage(a))+Number(onImage(3n*a)),1);
  }
}
// Compare exact rational negative binomial weights for the two choices.
let checked=0, minRatio=Infinity;
for(const a of [100,225,400]){
  for(const sign of [-1,1]){
    for(let d=0;d<=a/5;d++){
      const q=2*a+sign*d;
      const den=choose(q-1,a-1);
      for(let l=Math.sqrt(a);l<=2*Math.sqrt(a);l++){
        const h=sign*l,b=Math.floor(h*ln(2)/ln(3));
        for(const j of [b,b+1]){
          const num=choose(q+h-1,a+j-1);
          const floor=num*1000000n*2n**BigInt(Math.max(-h,0))/
            (den*2n**BigInt(Math.max(h,0)));
          assert(floor>0n);minRatio=Math.min(minRatio,Number(floor)/1e6);checked++;
        }
      }
    }
  }
}
console.log('ratios checked',checked,'rounded min',minRatio);

function sample(N){
  const s=ln(3)*Math.sqrt(ln(N))/(2*kappa**1.5);
  const critical=Math.floor(ln(N)/kappa),late=Math.ceil(8*ln(N));
  const times=[critical,late], mu=[new Map(),new Map()],next=[new Map(),new Map()];
  const hist=[new Map(),new Map()];
  let Z=0,maxValue=0;
  for(let x=N;x<3*N;x++){
    const w=1/x;Z+=w;
    let y=x;
    for(let k=0;k<=late+1;k++){
      if(k===critical||k===late){
        const i=k===late?1:0;
        add(mu[i],y,w);add(hist[i],y,1);
      }
      if(k===critical+1||k===late+1)add(next[k===late+1?1:0],y,w);
      maxValue=Math.max(maxValue,y);
      y=T(y);
    }
  }
  assert(3*maxValue+1<Number.MAX_SAFE_INTEGER);
  for(let i=0;i<2;i++){
    let sum=0,l1=0,square=0,peak=0,winner=0,peakP=0,peakAbove=0;
    const moved=new Map();
    for(const [y,w] of mu[i]){
      sum+=w;
      add(moved,T(y),w);
      if(y<=2)continue;
      square+=(w/Z)**2;
      if(y>s)peakAbove=Math.max(peakAbove,w/Z);
      peakP=Math.max(peakP,w/Z);
      if(hist[i].get(y)>peak){peak=hist[i].get(y);winner=y;}
    }
    assert(Math.abs(sum/Z-1)<1e-11);
    for(const y of new Set([...mu[i].keys(),...next[i].keys()])){
      const w=next[i].get(y)||0;
      assert(Math.abs((moved.get(y)||0)-w)<1e-11);
      l1+=Math.abs((mu[i].get(y)||0)-w)/Z;
    }
    // Recompute the number merging for the first time via two distinct
    // immediate ancestors. For T the odd preimage exists iff y=2 mod 3.
    const energy=A=>Array.from(A).reduce((v,[y,w])=>v+(w/Z)**2,0);
    let flux=0;
    for(const [x,w] of mu[i])if(x%2)flux+=2*(w/Z)*((mu[i].get(3*x+1)||0)/Z);
    assert(Math.abs(energy(next[i])-energy(mu[i])-flux)<1e-10);
    console.log([N,times[i],peak,winner,peak*Math.sqrt(ln(N))/N,s*peakP,
                 s*square,l1,flux,s*(mu[i].get(4)||0)/Z,s*peakAbove]
                 .map(z=>+z.toPrecision(8)).join(' '));
  }
}
console.log('N k max_count y sqrt(log N)*max_count/N s*max_prob s*collision L1 flux s*p4 s*maxAboveS');
for(const n of [10,14,18,20])sample(2**n);
