'use strict';
const assert = require('node:assert/strict');
const lambda=Math.log2(3),mu=1-lambda/2;
const close=(a,b,t=1e-9)=>assert(Math.abs(a-b)<t,[a,b].join(' vs '));
const hit=(D,n,k)=>(1n<<BigInt(n)) >= (1n<<BigInt(D))*3n**BigInt(k);
let words=0,stopped=0;
for(const D of [1,2,3,5,8]){
  const depth=18, direct=Array(depth+1).fill(0);
  const hits=Array.from({length:depth+1},(_,n)=>Array.from({length:n+1},(_,k)=>hit(D,n,k)));
  for(let w=0;w<2**depth;w++){
    let k=0,rev=0;words++;
    for(let n=1;n<=depth;n++){
      k+=(w>>(n-1))&1;
      if(hits[n][k]){
        assert.equal(n,Math.ceil(D+lambda*k));
        for(let r=1;r<=n;r++){
          rev+=(w>>(n-r))&1;
          assert(!hits[n-r][k-rev]);
          assert(r-lambda*rev>n-D-lambda*k);
        }
        direct[k]++;stopped++;break;
      }
    }
  }
  let active=[1],prob=Array(depth+1).fill(0);
  for(let n=1;n<=depth;n++){
    const next=Array(n+1).fill(0);
    active.forEach((v,k)=>{next[k]+=v;next[k+1]+=v});
    for(let k=0;k<=n;k++)if(hits[n][k]){
      prob[k]+=next[k]*2**(depth-n);next[k]=0;
    }
    active=next;
  }
  assert.deepEqual(prob,direct);
  assert.equal([...active,...prob].reduce((a,b)=>a+b),2**depth);
}
console.log({words,stopped});
// True labels up to the finite limit. A new orbit must reach a verified label.
const g=new Int8Array(2**20+8).fill(-1);
g[1]=0;g[5]=1;
for(let i=2;i<g.length;i++)if(g[i]<0){
  let x=i,steps=0;
  while(!(x<g.length&&g[x]>=0)){
    x=x%2?(3*x+1)/2:x/2;assert(Number.isSafeInteger(x)&&++steps<10000);
  }
  g[i]=g[x];
}
const prefix=new Uint32Array(g.length);
for(let i=1;i<g.length;i++)prefix[i]=prefix[i-1]+g[i];
let bridges=0,totalDiff=0;
for(const N of [61,127,256,1000,4096,65536,262144]){
  // Twelve subcells per unit resolve all discontinuities of the rotation.
  let d=0,edges=0;
  for(let i=N;i<2*N-1;i++)edges+=+(g[i]!==g[i+1]);
  for(let l=N*12;l<24*N;l++){
    const first=l<16*N,x=(l+.5)/12,m=Math.floor(x),y=Math.floor(x*3/(first?2:4));
    assert(y>=N&&y<2*N);
    let p=0,q=0;
    for(let j=m-5;j<=m+5;j++){
      if(j<N||j>=2*N||j%(first?2:4)!==1)continue;
      const b=(3*j+1)/(first?2:4);
      if(b>=N&&b<2*N){p=j;q=b;break}
    }
    assert(p&&q&&g[p]===g[q]&&Math.abs(q-y)<=9);bridges++;
    if(g[m]!==g[y]){
      d+=Math.log2(1+1/l);totalDiff++;
      let separations=0;
      for(const [a,b] of [[m,p],[y,q]])for(let j=Math.min(a,b);j<Math.max(a,b);j++)
        separations+=+(g[j]!==g[j+1]);
      assert(separations>=1);
    }
  }
  assert(d*N<=100*edges);
  if(Number.isInteger(Math.sqrt(N))){
    const h=Math.sqrt(N);
    let diffs=0;
    for(let m=N;m<2*N;m++){
      const ones=prefix[m+h]-prefix[m],v=g[m]?h-ones:ones;diffs+=v;
      if(N<=4096){
        let c=0;for(let q=1;q<=h;q++)c+=+(g[m]!==g[m+q]);
        assert.equal(v,c);
      }
    }
    console.log({N,edges,rotation:d,W:diffs/N/h});
  }
}
console.log({bridges,totalDiff});

function law(D){
  let active=[1],p=[];
  for(let n=1;n<2600;n++){
    const next=Array(n+1).fill(0);
    active.forEach((v,k)=>{next[k]+=v/2;next[k+1]+=v/2});
    let left=0;
    for(let k=0;k<=n;k++)if(next[k]){
      if(n-lambda*k>=D){
        assert.equal(n,Math.ceil(D+lambda*k));
        p.push([n,k,next[k]]);next[k]=0;
      }else left+=next[k];
    }
    if(left<1e-14)break;
    active=next;
  }
  let a=0,v=0,l=0,prob=0;
  for(const [n,k,z] of p){prob+=z;a+=z*(k-n/2);v+=z*(k-n/2)**2;l+=z*n}
  close(prob,1);close(a,0,1e-8);close(v,l/4,1e-7);assert(l<=(D+1)/mu+1e-8);
  return p;
}
let convolutions=0;
for(const D of [1,3,8,16,32,64]){
  const M=4096,Q=new Float64Array(M),f=Array.from({length:M},(_,i)=>g[Math.floor(1024*2**(i/M))]);
  const weights=new Float64Array(M);
  for(const [,k,z] of law(D))weights[Math.round(M*(D+lambda*k))%M]+=z;
  const shifts=[];weights.forEach((p,r)=>{if(p)shifts.push([r,p])});
  for(const [r,p] of shifts)for(let i=0;i<M;i++)Q[i]+=p*f[(i+r)%M];
  const pair=new Float64Array(M);
  for(const [r,p] of shifts)for(const [s,q] of shifts)pair[(r-s+M)%M]+=p*q;
  let viaDiff=0;
  pair.forEach((p,r)=>{
    if(!p)return;
    convolutions++;
    let d=0;for(let i=0;i<M;i++)d+=Math.abs(f[i]-f[(i+r)%M]);
    viaDiff+=p*d/(2*M);
  });
  close(viaDiff,Q.reduce((a,x)=>a+x*(1-x),0)/M);
  const coeff=(a,r)=>a.reduce(([x,y],z,i)=>[
    x+z*Math.cos(2*Math.PI*i*r/M),y-z*Math.sin(2*Math.PI*i*r/M)
  ],[0,0]);
  for(const r of [0,1,7,61,233,1055]){
    const [x,y]=coeff(f,r),[c,d]=coeff(weights,-r),[u,v]=coeff(Q,r);
    close(u/M,(x*c-y*d)/M);close(v/M,(x*d+y*c)/M);
  }
}
let cells=0,changed=0;
for(const N of [32,75,128,257,512]){
  for(let m=N;m<2*N;m++)for(let n=N;n<2*N;n++){
    const a=Math.floor(m*n/N),b=Math.floor((11*m+9)*(11*n+10)/(121*N));
    assert(0<=b-a&&b-a<=4);cells++;
    if(g[a]!==g[b]){
      changed++;
      let hits=0;for(let j=a;j<b;j++)hits+=+(g[j]!==g[j+1]);
      assert(hits>0);
    }
  }
}
console.log({convolutions,cells,changed});
