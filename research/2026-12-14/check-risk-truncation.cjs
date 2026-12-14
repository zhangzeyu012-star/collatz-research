// node check-risk-truncation.cjs
'use strict';
const assert=require("node:assert/strict");
const T=x=>x%2?(3*x+1)/2:x/2;
const limit=1<<18, TMAX=limit*3/2+3;
const count=new Uint32Array(TMAX+1);
const isBad=x=>Number.isInteger(Math.sqrt(x))||Number.isInteger(Math.sqrt(x-1));
let checks=0;
for(const K of [16,64,256,1024,4096,16384]){
  const cache=new Map();
  function risk(n){
    const path=[],seen=new Set();let x=n;
    while(x>K&&!isBad(x)&&!cache.has(x)&&!seen.has(x)){
      path.push(x);seen.add(x);x=T(x);
      assert(Number.isSafeInteger(x)&&path.length<100000);
    }
    const v=x<=K?0:cache.has(x)?cache.get(x):1;
    for(const z of path)cache.set(z,v);return v;
  }
  let odd=0,error=0,best=0,at=0;
  for(let n=1;n<=TMAX;n++)count[n]=count[n-1]+risk(n);
  for(let n=1;n<=limit;n++){
    if(n%2)odd+=risk(T(n));
    error+=risk(n)-risk(T(n));
    if(n>K&&!isBad(n))assert.equal(risk(n),risk(T(n)));
    assert.equal(count[n],count[Math.floor(n/2)]+odd+error);
    if(count[n]/n>best){best=count[n]/n;at=n;}
    checks++;
  }
  console.log({K,at,numerator:count[at],atLimit:count[limit]});
}
console.log({checks});

