// node check-clock-order.cjs
// Full interval sweep. Endpoints represented by ordinary Numbers in log coordinates.
// Separately evaluate each aligned event by comparing shifted integer cells.
'use strict';
const assert=require('node:assert/strict');
const a=Math.log(2),b=Math.log(3),kappa=a-b/2;
const T=x=>{assert.ok(x>0&&Number.isSafeInteger(x));return x%2?(3*x+1)/2:x/2;};
function timeTo(y){
  const known=new Map([[1,-1],[y,0]]);
  return x=>{
    const path=[];
    while(!known.has(x)){
      assert.ok(path.length<10000);
      path.push(x);x=T(x);
    }
    let j=known.get(x);
    while(path.length)known.set(path.pop(),j<0?-1:++j);
    return j;
  };
}
const ks=[0,1,2,4,8,12,20,32];
let eventsTotal=0, slabs=0, pairs=0, links=0, tested=0;
const near=(x,y)=>assert.ok(Math.abs(x-y)<2e-8,[x,y,x-y].join(' '));
const wrap=x=>x-b*Math.floor(x/b);
const H=[1,5,85].map(timeTo);
function calc(N,H){
  const e=[];
  let mass=0;
  function arc(l,r,h){
    if(r>l)e.push([l,h,1],[r,h,-1]);
  }
  let start=N;
  for(let x=N+1;x<=3*N;x++){
    const h=H(start);
    if(x<3*N&&H(x)===h)continue;
    if(h>=0){
      const len=Math.log(x/start),l=wrap(Math.log(start)-h*a);
      arc(l,Math.min(l+len,b),h);arc(0,l+len-b,h);
      mass+=len/b;
    }
    start=x;
  }
  eventsTotal+=e.length;e.sort((p,q)=>p[0]-q[0]||p[2]-q[2]);
  const A=new Set(),C=ks.map(()=>0),B=ks.map(()=>0);
  let err=0,last=0,area=0;
  for(const [r,h,dir] of e){
    const w=(r-last)/b;
    if(A.size&&w>1e-12){
      slabs++;
      // Best integer interval maximizes 2 * #inside - length.
      const sorted=Array.from(A).sort((x,y)=>x-y);
      let gain=0,best=0,prev=-Infinity;
      for(const x of sorted){
        gain=Math.max(1,gain+2-(x-prev));
        best=Math.max(gain,best);prev=x;
      }
      err+=(A.size-best)*w;area+=A.size*w;
      for(let j=0;j<ks.length;j++){
        const k=ks[j];let sum=0;
        for(const h of sorted)if(A.has(h+k))sum++;
        C[j]+=w*sum;B[j]+=w*Math.max(0,A.size-k);
        assert.ok(Math.abs(sum-Math.max(A.size-k,0))<=3*(A.size-best));
      }
    }
    if(dir===1){assert.ok(!A.has(h));A.add(h);}else assert.ok(A.delete(h));
    last=r;
  }
  assert.equal(A.size,0);near(mass,area);near(C[0],mass);
  // Direct integration on theta: map one integer cell to at most five pieces.
  for(let j=0;j<ks.length;j++){
    const k=ks[j];let total=0;
    for(let x=N;x<3*N;x++){
      const h=H(x);if(h<0)continue;
      const l=Math.log(x/N),r=Math.log((x+1)/N);
      let z=l,steps=0;
      while(z<r-1e-13){
        assert.ok(++steps<=10);
        const u=wrap(z+k*a+1e-13);
        const y=Math.min(3*N-1,Math.max(N,Math.floor(N*Math.exp(u))));
        let end=Math.min(r,z+Math.log((y+1)/N)-u+1e-13);
        assert.ok(end>z);
        if(H(y)===h+k)total+=(end-z)/b;
        z=end;pairs++;
      }
    }
    near(total,C[j]);assert.ok(Math.abs(C[j]-B[j])<=3*err+1e-8);
  }
  return [mass,err,Math.max(...C.map((v,j)=>Math.abs(v-B[j]))),C[4],B[4],C[6]];
}
for(const exponent of [9,12,15]){
  const N=2**exponent,n=Math.log(N)/kappa,F=Math.floor(Math.exp(n**.25));
  function info(x){
    let j=0;
    while(x>F){x=T(x);j++;}
    return {j,x};
  }
  for(let x=N;x<3*N;x++){
    const J=info(x);
    for(const k of ks){
      const y=Math.floor(N*Math.exp(wrap(Math.log((x+.375)/N)+k*a)));
      const K=info(y),D=k+J.j-K.j;
      let A=x,B=y;
      for(let i=0;i<k;i++)B=T(B);
      for(let i=0;i<J.j&&i+k<K.j;i++){
        if(A===B){
          assert.equal(D,0);assert.equal(J.x,K.x);links++;
          for(const [i,v] of [1,5,85].entries())if(F>=v&&H[i](x)>=0)assert.equal(H[i](y),k+H[i](x));
          break;
        }
        A=T(A);B=T(B);
      }
      tested++;
    }
  }
  for(const [i,y] of [1,5,85].entries())
    console.log(N,y,...calc(N,H[i]).map(x=>x.toFixed(7)));
}
console.log({eventsTotal,slabs,pairs,links,tested});
