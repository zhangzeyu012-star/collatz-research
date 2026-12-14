// node check-long-rotation.cjs
'use strict';
const assert = require('node:assert/strict');
const step = x => x%2===0 ? x/2 : (3*x+1)/2;
function read(x,j){
  let v=0,p=0;
  for(let t=0;t<j;t++){v=v*2+x%2;p+=x%2;x=step(x);}
  return [x,v,p];
}
// Exact fibers from section 5.1: enumerate all CRT classes even when p<h.
let fibers=0,inputs=0;
for(let j=0;j<=8;j++)for(let h=1;h<=5;h++){
  const w=3,m=3**h,counts=new Map(),seen=new Set();
  for(let x=0;x<2**(j+w)*m;x++){
    const [X,u,p]=read(x,j), F=2**j*X-3**p*x;
    if(x<2**j){
      assert(!seen.has(p+','+F));seen.add(p+','+F);
    }
    const k=(u*m+X%m)*2**w+read(X,w)[1];
    counts.set(k,(counts.get(k)||0)+1);inputs++;
  }
  assert.equal(seen.size,2**j);
  let expected=0;
  for(let x=0;x<2**j;x++){
    const [X,u,p]=read(x,j), mod=3**Math.min(p,h);
    for(let r=X%mod;r<m;r+=mod)for(let v=0;v<2**w;v++){
      assert.equal(counts.get((u*m+r)*2**w+v),mod);
      fibers++;expected++;
    }
  }
  assert.equal(counts.size,expected);
}
console.log({fibers,inputs});
let seed=180743951;
function random32(){
  seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;
}
function numberAt(bits){
  let x=1n;
  for(let j=0;j<bits;j+=32)x=(x<<32n)+BigInt(random32());
  return x;
}
const J=12n,M=1n<<J,target=13n,table=[];
for(let i=0;i<Number(M);i++){
  const [y,u,p]=read(i,Number(J));
  table.push([3n**BigInt(p),BigInt(y)]);
}
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
function color(x){
  let cost=0;
  while(x>=M*target){
    const [m,c]=table[Number(x&(M-1n))];
    x=m*(x>>J)+c;
    if(++cost>1000000)throw Error("long orbit");
  }
  while(x!==1n && x!==target){
    x=T(x);if(++cost>1000000)throw Error("long tail");
  }
  return +(x===target);
}
for(let n=1n;n<=20000n;n++){
  let x=n;
  while(x!==1n&&x!==target)x=T(x);
  assert.equal(color(n),+(x===target));
}
function sample(bits,count){
  const cases=Array(8).fill(0),singles=[0,0,0];
  for(let i=0;i<count;i++){
    const x=numberAt(bits),vals=[x,5n*x,7n*x].map(color);
    cases[4*vals[0]+2*vals[1]+vals[2]]++;
    vals.forEach((c,j)=>singles[j]+=c);
  }
  const means=singles.map(k=>k/count);
  const tv=cases.reduce((sum,k,i)=>{
    const pr=means.reduce((a,p,j)=>a*((i>>(2-j))&1?p:1-p),1);
    return sum+Math.abs(pr-k/count)/2;
  },0);
  console.log({bits,count,cases,means,tv});
}
for(const bits of [64,256,1024])sample(bits,20000);

