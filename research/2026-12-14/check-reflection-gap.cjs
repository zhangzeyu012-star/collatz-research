'use strict';
// Check grid moments, the simultaneous-shift inequality and the elementary
// finite graph obstruction for fixed N. The latter uses a separate greedy choice.
const assert=require('node:assert/strict');
const T=x=>x%2?(3*x+1)/2:x/2;
const pi=Math.PI;
for(const [m,l,N] of [[2,1,8192],[3,1,32768],[4,1,262144],[2,2,262144]]){
  assert(4*6**(m+2*l)<N);
  const w=Array.from({length:m+2},(_,i)=>i<1||i>m?0:Math.sqrt(2/(m+1))*Math.sin(pi*i/(m+1)));
  const sine=Float64Array.from({length:N},(_,i)=>Math.sin(2*pi*i/N));
  let s2=0,s4=0,positive=0,error2=0;
  const grid=new Float64Array(N);
  const freq=Array.from({length:2*l+m+1},(_,i)=>Array.from({length:2*l+m+1},(_,j)=>2**i*3**j));
  for(let x=0;x<N;x++){
    let mn=Infinity,mx=-Infinity;
    for(let a=-l;a<=l;a++)for(let b=-l;b<=l;b++){
      let s=0;
      for(let i=1;i<=m;i++)for(let j=1;j<=m;j++){
        s+=w[i]*w[j]*sine[(x*freq[l+i+a][l+j+b])%N];
      }
      if(!a&&!b)grid[x]=s;
      mn=Math.min(mn,s);mx=Math.max(mx,s);
    }
    const v=grid[x];
    s2+=v*v;s4+=v**4;positive+=Number(v>=0.5);
    error2+=Math.max(mx-v,v-mn)**2;
  }
  for(let x=0;x<N;x++)assert(Math.abs(grid[x]+grid[(N-x)%N])<1e-12);
  assert(Math.abs(s2/N-.5)<1e-10&&s4/N<=63&&positive/N>=1/2016);
  assert(Math.sqrt(error2/N)<=4*l*pi/m+4*l*l*(pi/m)**2);
  console.log({m,l,N,s2:s2/N,s4:s4/N,positive:positive/N,maxShiftL2:Math.sqrt(error2/N)});
}
// Independent finite construction. Link two landing labels if they can
// represent a prohibited target. Choose a weighted independent set of labels.
const N=32768;
for(const radius of [0,2,8])for(const K of [N/2,N/4,N/8,N/16]){
  const hit=new Int32Array(N+radius+1),weight=new Int32Array(K+1);
  const edges=Array.from({length:K+1},()=>new Set());
  for(let i=1;i<=N+radius;i++){
    let y=i,t=0;
    while(y>K){y=T(y);assert(++t<5000)}
    hit[i]=y;
    if(i<=N)weight[y]++;
  }
  for(let t=N-radius;t<=N+radius;t++)for(let i=1;i<t;i++){
    edges[hit[i]].add(hit[t-i]);
  }
  const keys=Array.from({length:K},(_,i)=>i+1);
  const score=i=>weight[i]/(1+edges[i].size);
  keys.sort((a,b)=>score(b)-score(a)||a-b);
  const kept=new Set();
  for(const y of keys)if(!edges[y].has(y)&&![...edges[y]].some(v=>kept.has(v)))kept.add(y);
  const inside=i=>kept.has(hit[i]);
  let count=0;
  for(let x=1;x<=N;x++)count+=Number(inside(x));
  for(let x=K+1;x<=N+radius;x++)if(T(x)<=N+radius)assert.equal(inside(x),inside(T(x)));
  for(let t=N-radius;t<=N+radius;t++)for(let i=1;i<t;i++)assert(!(inside(i)&&inside(t-i)));
  console.log({radius,K,count});
}
