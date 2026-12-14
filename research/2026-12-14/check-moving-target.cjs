'use strict';
const assert=require('node:assert/strict');
const T=x=>x%2?(3*x+1)/2:x/2;
// Compare a directed walk with the minimum labels from the induced graph.
let checks=0;
for(const N of [16,64,256,1024,4096,16384,65536]){
  const Y=Math.ceil(N*Math.log(N));
  const parent=Int32Array.from({length:Y},(_,x)=>x);
  function root(x){
    while(x!==parent[x]){parent[x]=parent[parent[x]];x=parent[x];}
    return x;
  }
  for(let x=1;x<Y;x++){
    const y=T(x);
    if(y<Y){
      const a=root(x),b=root(y);
      parent[Math.max(a,b)]=Math.min(a,b);
    }
  }
  const min=new Map(),end=new Int32Array(Y),counts=new Int32Array(N+1);
  for(let x=1;x<Y;x++){
    if(!end[x]){
      let y=x;
      const chain=[],path=new Map();
      while(y<Y&&!end[y]&&!path.has(y)){
        path.set(y,chain.length);chain.push(y);y=T(y);
      }
      let code=y;
      if(y<Y)code=end[y]||-chain.slice(path.get(y)).reduce((a,b)=>Math.min(a,b));
      for(const z of chain)end[z]=code;
    }
    if(!min.has(end[x]))min.set(end[x],x);
    assert.equal(root(x),min.get(end[x]));checks++;
    if(x<=N)counts[root(x)]++;
  }
  let best=0,index=0;
  for(let x=2;x<=N;x++)if(counts[x]>best){best=counts[x];index=x;}
  console.log({N,Y,outside:N-counts[1],index,best});
}
console.log({checks});
