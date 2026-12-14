"use strict";
// node check-odd-sign.cjs
const assert=require("node:assert/strict");
const two=n=>1n<<BigInt(n);
const three=n=>3n**BigInt(n);
const rows=[
  [2,3,5320,220,179900],
  [53,84,5980,720,179700],
  [665,1054,5999,6600,176000],
];
for(const [a,b,R,lo,hi] of rows){
  const r=two(b),s=three(a);
  assert(r<s&&s<2n*r);
  assert(BigInt(R)*s*two(15)<6000n*r*(two(15)-1n));
  let minGap=Infinity;
  for(let k=lo;k<=hi;k++){
    const Q=Math.min((k-36)/2,59999);
    assert(Q>b+1+30);
    assert(k>a.toString(2).length+45);
    const gap=3*Q-k-3*(b+1);
    assert(gap>13);
    minGap=Math.min(minGap,gap);
  }
  console.log({a,b,R,lo,hi,minGap});
}
assert(3n**632n>two(1000));
assert(26*1000-368*220 < -40000);
assert(two(15)*5999n<6000n*(two(15)-1n));
function step(y){
  let x=3n*y+1n,a=0;
  while(!(x&1n)){x>>=1n;a++;}
  return [x,a];
}
// Exact order tests on genuine odd paths. Normalize any four offsets by
// fixed dyadic factors from the starting prefix. Break when span exceeds one.
let checks=0,strict=0,zero=0;
for(let x=3n;x<2500n;x+=2n){
  let Y=[x],A=[0];
  for(let i=0;i<21;i++){
    let [y,a]=step(Y[i]);Y.push(y);A.push(A[i]+a);
  }
  for(let j=1;j<=5;j++)for(let l=j;l<=6;l++)for(let t=l+1;t<=8;t++){
    let prev=null;
    for(let i=0;i<=12;i++){
      const indexes=[0,t,j,l],K=indexes.map(s=>A[s+i]-A[s]);
      if(Math.max(...K)-Math.min(...K)>1)break;
      const linear=v=>v[0]+v[1]-v[2]-v[3];
      let d=linear(indexes.map((s,h)=>two(K[h])*Y[s+i]));
      const e=linear(K.map(v=>two(v)));
      let next=linear(indexes.map((s,h)=>two(A[s+i+1]-A[s])*Y[s+i+1]));
      assert.equal(3n*d+e,next);
      if(prev!==null)assert.equal(prev,d);
      if(d!==0n){assert(d*next>0n);strict++;}
      else zero++;
      prev=next;checks++;
    }
  }
}
console.log({checks,strict,zero});
// A 3 vs 3 relation can change sign through zero.
let Y=[27n,31n,33n,11n,15n,19n],K=[0,0,0,1,1,1],dif=[];
for(let j=0;j<=2;j++){
  if(j<2) assert(Math.max(...K)-Math.min(...K)<=1);
  dif.push(Y.reduce((acc,y,i)=>acc+(i<3?1n:-1n)*two(K[i])*y,0n));
  Y=Y.map((y,i)=>{const [z,a]=step(y);K[i]+=a;return z;});
}
assert.deepEqual(dif,[1n,0n,-4n]);
console.log({triple:dif.map(String)});
// Verify the Laurent factorization with exact integer coefficient maps,
// including cancellation of all terms involving the other shift D.
function product(A,B){
  const T=new Map();
  for(const [u,k,c] of A)for(const [v,j,d] of B){
    const p=(u+v)+","+(k+j);
    T.set(p,(T.get(p)||0)+c*d);
  }
  return [...T].filter(([,v])=>v).map(([k,v])=>[...k.split(",").map(Number),v])
    .sort(([u,j],[v,k])=>u-v||j-k);
}
let identities=0;
for(let s=2;s<=45;s++)for(let r=1;r<s;r++){
  const P=n=>[[s*n,0,1],[-s*n,0,-1],[r*n,1,-1],[-r*n,1,1]];
  const id=[[0,0,1]];
  const left=product([...P(2),...product([[r,0,-1],[-r,0,-1]],P(1))],id);
  const right=[s+r,s-r,2*s].reduce((A,v)=>product(A,[[v,0,1],[0,0,-1]]),[[-2*s,0,1]]);
  assert.deepEqual(left,right);
  identities++;
}
console.log({identities});
