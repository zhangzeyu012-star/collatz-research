// node check-angle-profile.cjs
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
for(let m0 of [1,5,7,11])for(let j=0;j<=6;j++)for(let h=0;h<=4;h++){
  const w=3,m=m0*3**h,counts=new Map(),seen=new Set();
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
const crypto=require("node:crypto");
function draw(bits,rng){
  const X=1n<<BigInt(bits);
  for(;;){
    const byteCount=(bits+64)/8;
    const V=BigInt("0x"+rng(byteCount+9).toString("hex"));
    const y=(X<<64n)+((V>>64n)&((X<<65n)-1n));
    if((V% (1n<<64n))*y<(X<<128n))return y;
  }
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
  const stream=crypto.createHash("shake256",{outputLength:(bits/8+17)*count*3}).update("check-v1-"+bits).digest();
  let pos=0;
  function rng(n){pos+=n;assert(pos<=stream.length);return stream.subarray(pos-n,pos);}
  const X=1n<<BigInt(bits);
  const offsets=[bits/4,bits/2,bits*3/4,bits];
  const diff=offsets.map(()=>0);
  let on=0;
  for(let i=0;i<count;i++){
    const y=draw(bits,rng),g=color(y>>64n);on+=g;
    offsets.forEach((j,k)=>{
      // ratio 1+2^-j
      const y1=y+(y>>BigInt(j));
      const z=y1>=(3n*X<<64n)?y1/3n:y1;
      diff[k]+=g^color(z>>64n);
    });
  }
  const p=on/count;
  console.log({bits,count,on,diff,normalized:diff.map(a=>+(1-a/count/(2*p*(1-p))).toFixed(5))});
}
for(const bits of [128,512,2048])sample(bits,12000);

