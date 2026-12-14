// node sample-clock-holes.cjs
// Deterministic pseudorandom diagnostic. Actual integer input at every rotation.
// Does not approximate the full limiting integral by an error-certified formula.
'use strict';
const assert=require('node:assert/strict');
let seed=0xa711be3;
function rnd(){
  seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;
  return seed>>>0;
}
function randomBits(b){
  let x=0n;
  for(let i=0;i<b;i+=32)x=(x<<32n)+BigInt(rnd());
  return x&((1n<<BigInt(b))-1n);
}
const step=x=>(x&1n)?(3n*x+1n)>>1n:x>>1n;
const B=14n,base=1n<<B;
const shift=[],coef=[];
for(let i=0n;i<base;i++){
  let x=i,m=1n;
  for(let j=0n;j<B;j++){if(x&1n)m*=3n;x=step(x);}
  shift.push(x);coef.push(m);
}
const cache=new Map([[1n,0]]);
function first(x){
  let k=0;
  while(x>=base){
    const r=Number(x&(base-1n));
    x=(x>>B)*coef[r]+shift[r];k+=Number(B);
    assert.ok(k<1000000);
  }
  const path=[];
  while(!cache.has(x)){path.push(x);x=step(x);assert.ok(path.length<1e6);}
  let h=cache.get(x);while(path.length)cache.set(path.pop(),++h);
  return k+h;
}
for(let i=0;i<1000;i++){
  let x=randomBits(90)+1n,h=0;
  const v=first(x);while(x!==1n){x=step(x);h++;}
  assert.equal(h,v);
}
for(const b of [16,32,64,128,256,512,1024]){
  const N=1n<<BigInt(b), n=b*Math.log(2)/(Math.log(2)-Math.log(3)/2);
  const M=Math.ceil(8*Math.sqrt(n)), count=256;
  let rel=0,mid=0,wide=0;
  for(let i=0;i<count;i++){
    let x;
    do{x=N+randomBits(b+1);}while((BigInt(rnd())*x)>=(N<<32n));
    let P=(x<<40n)+randomBits(40),Q=1n<<40n;
    const h=first(x),idx=[0];
    for(const sign of [1,-1]){
      let p=P,q=Q;
      for(let j=1;j<=M;j++){
        if(sign===1){p*=2n;if(p>=3n*N*q)q*=3n;}
        else{q*=2n;if(p<N*q)p*=3n;}
        const y=p/q;assert.ok(y>=N&&y<3n*N);
        const g=first(y);
        if(g===h+j*sign)idx.push(j*sign);
        if(sign===1&&j===Math.round(Math.sqrt(n))&&g>h+j)mid++;
      }
    }
    idx.sort((v,w)=>v-w);
    let gain=0,best=0,prev=-Infinity;
    for(const v of idx){gain=Math.max(1,gain+2-(v-prev));best=Math.max(gain,best);prev=v;}
    rel+=(idx.length-best)/idx.length;wide+=idx.length/Math.sqrt(n);
  }
  console.log({bits:b,M,meanLocalHoles:rel/count,reversals:mid,meanWidth:wide/count});
}
