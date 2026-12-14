'use strict';
const assert = require('node:assert/strict');
const T = x=>x%2?(3*x+1)/2:x/2;
function move(s,d,b) {
  const g=3**s;
  if(d%2===0)return [s,b?(3*d+1-g)/2:d/2,false];
  if(!b)return [s+1,(3*d+1)/2,false];
  if(s)return [s-1,(d-g/3)/2,false];
  return [1,(1-3*d)/2,true];
}
for(let start=-512;start<=512;start++){
  let s=0,d=start;
  for(let i=0;d||s;i++){
    assert(i<200);
    const word= d===-1?'101':(d%2===0?'0':'0'+'0'.repeat(v2((3*d+1)/2))+'1');
    for(const bit of word)[s,d]=move(s,d,Number(bit));
    assert.equal(s,0);
  }
}
function v2(x){
  let n=0;
  while(x%2===0){n++;x/=2;}
  return n;
}
let tests=0,swaps=0,coincidences=0;
const depth=16,fail=Array(depth+1).fill(0);
for(let b0=2**depth;b0<2**(depth+1);b0++)for(let j=0;j<3;j++){
  let B=b0,A=3*B-j,s=1,d=-j,flip=false,q=1;
  for(let t=1;t<=depth;t++){
    const [u,v,rev]=move(s,d,(flip?A:B)%2);
    if(rev){flip=!flip;swaps++;}
    q+=A%2-B%2;A=T(A);B=T(B);s=u;d=v;
    assert((flip?-q:q)===s && Number.isSafeInteger(d));
    assert.equal(flip?B:A,3**s*(flip?A:B)+d);
    assert.equal(s===0 && d===0,A===B && q===0);
    if(A===B && q!==0)coincidences++;
    if(s||d)fail[t]++;
    tests++;
  }
}
console.log({tests,swaps,coincidences,fail});
// Holding until the parity of the displacement first becomes odd.
let holding=0;
for(let s=1;s<=16;s++){
  const m=1+v2(3**s-1);
  for(let d=0;d<2**m;d++){
    let stuck=0;
    for(let r=0;r<2**m;r++){
      let D=d;
      for(let i=0;i<m;i++){
        const [S,v]=move(s,D,(r>>i)&1);
        if(S!==s)break;
        D=v;
        if(i===m-1)stuck++;
      }
    }
    assert(2*stuck<=2**m);holding++;
  }
}
console.log({holding});
function first(x,y){
  let d=0,delta=0;
  for(let t=0;t<500;t++){
    if(x===y)return {d,t,delta};
    if(x===1 && y>2)return;
    assert(3*x+1<Number.MAX_SAFE_INTEGER);
    if(x%2){d++;delta+=Math.log1p(1/(3*x));}
    x=T(x);
  }
}
// Exercise nonperiodic and periodic targets, without presuming that all
// starting points ever reach any particular target.
let includes=0,inspected=0,maxErr=0;
for(const y of [1,2,4,5,7,27]){
  for(let z=1024;z<2**18;z++){
    const B=Math.ceil(z/3),j=3*B-z,l=Math.floor(Math.log2(z)/2);
    if(B/2**l<=y)continue;
    let a=z,b=B,q=1;
    for(let t=0;t<l;t++){q+=a%2-b%2;a=T(a);b=T(b);}
    inspected++;
    if(a!==b||q!==0)continue;
    const u=first(z,y);if(!u)continue;
    const v=first(B,y);
    assert(v && u.t===v.t && u.d+1===v.d);
    const e=Math.abs(u.delta-v.delta-Math.log1p(j/z));
    assert(e<1e-12 && u.delta+Math.log1p(2/z)<=v.delta+Math.log1p(2/B)+1e-12);
    assert((4-j)*z*z>=(j*j+4*j)*z+2*j*j);
    maxErr=Math.max(maxErr,e);includes++;
  }
}
console.log({inspected,includes,maxErr});
function profile(N,k){
  const data=new Map();
  for(let x=N;x<3*N;x++){
    let y=x;
    for(let i=0;i<k && y>2;i++){
      assert(3*y+1<Number.MAX_SAFE_INTEGER);
      y=T(y);
    }
    if(y>2){
      if(!data.has(y))data.set(y,[]);
      data.get(y).push(x);
    }
  }
  const row=[];
  for(const h of [1,4,16,64,256]){
    let best=0,end=0;
    for(const [y,a] of data){
      if(a.length<=best)continue;
      for(let i=0,l=0;i<a.length;i++){
        while((a[i]-a[l])*h>N)l++;
        if(i-l+1>best){best=i-l+1;end=y;}
      }
    }
    row.push([h,best,end,+(h*best*Math.sqrt(Math.log(N))/N).toFixed(6)]);
  }
  console.log(N,k,JSON.stringify(row));
}
for(const N of [2**14,2**17,2**19]){
  profile(N,Math.floor(Math.log(N)/(Math.log(2)-Math.log(3)/2)));
  profile(N,Math.ceil(8*Math.log(N)));
}
