'use strict';
const assert=require('node:assert/strict');
const N=16384;
const T=x=>x%2?(3*x+1)/2:x/2;
// A vertex in [1,H] is in the component of 1 precisely when its forward
// trajectory hits 1 before the first exit. Propagate this by reverse search.
for(const H of [N,2*N,4*N,8*N,16*N,32*N,64*N]){
  const good=new Uint8Array(H+1),queue=[1];
  good[1]=1;
  for(let head=0;head<queue.length;head++){
    const y=queue[head];
    for(const x of [2*y,(2*y-1)/3]){
      if(!Number.isInteger(x)||x<1||x>H||good[x])continue;
      assert.equal(T(x),y);good[x]=1;queue.push(x);
    }
  }
  const B=[];
  for(let x=1;x<=N;x++)if(!good[x])B.push(x);
  const counts=[];
  for(let k=1;k<=8;k++){
    let hits=0;
    for(const y of B) {
      if(k*y>=N)break;
      for(const x of B) {
        const z=N-x-k*y;
        if(z<=0)break;
        if(good[z])continue;
        let j=1;
        while(j<k&&!good[x+j*y])j++;
        if(j===k)hits++;
      }
    }
    counts.push(hits);
  }
  assert.equal(counts[0],[997422,110238,21000,486,168,48,0][Math.log2(H/N)]);
  console.log(H,B.length,counts.join(' '));
}
