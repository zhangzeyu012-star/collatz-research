'use strict';
// Finite algebra checks with explicit units 2^(a*n)*3^(b*n) at n=2,3.
// Includes minors with exact cancellations and extra dependent columns.
const assert=require('node:assert/strict');
function det(A){
  if(!A.length)return 1n;
  return A[0].reduce((s,x,j)=>s+(j%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n);
}
function terms(A,sign,a,b,emit){
  if(!A.length){emit(sign,a,b);return}
  for(const [k,[i,j]] of A[0].entries())
    terms(A.slice(1).map(r=>r.filter((_,l)=>l!==k)),k%2?-sign:sign,a+i,b+j,emit);
}
const arr=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const sum=a=>a.reduce((x,y)=>x+y,0n);
let seed=42,zero=0,nonzero=0,cancelled=0,total=0;
const rnd=k=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%k};
for(let d=1;d<=5;d++)for(let trial=0;trial<60;trial++){
  const R=2,step=2*d*R+5;
  const A=arr(d+1,i=>arr(d,()=>[(i+1)*step+rnd(5)-2,rnd(4)]));
  if(trial%3===0)A[1]=A[0].map(([a,b])=>[a+step,b]);
  const groups=new Map();
  const poly=arr(d+1,i=>{
    const B=A.filter((_,k)=>i!==k),map=new Map();
    const center=((d+1)*(d+2)/2-i-1)*step;
    terms(B,i%2?-1n:1n,0,0,(s,a,b)=>{
      assert(Math.abs(a-center)<=d*R);
      const key=a+','+b;
      assert(!groups.has(key)||groups.get(key)===i);
      groups.set(key,i);map.set(key,(map.get(key)||0n)+s);
    });
    for(const v of map.values())if(v===0n)cancelled++;
    return map;
  });
  for(const n of [2,3]){
    const value=([a,b])=>2n**BigInt(a*n)*3n**BigInt(b*n);
    const M=A.map(row=>row.map(value));
    const D=arr(d+1,i=>(i%2?-1n:1n)*det(M.filter((_,j)=>j!==i)));
    for(let i=0;i<=d;i++){
      const t=sum([...poly[i]].map(([k,x])=>x*value(k.split(',').map(Number))));
      assert.equal(t,D[i]);if(t===0n)zero++;else nonzero++;
    }
    for(const row of M)row.push(row[0]*9n,row[d-1]*4n);
    const coeff=arr(d+2,()=>BigInt(rnd(201)-100));
    const Y=M.map(r=>sum(r.map((v,j)=>v*coeff[j])));
    assert.equal(sum(D.map((v,i)=>v*Y[i])),0n);
    assert.equal(sum(D)*Y[0],sum(D.map((v,i)=>v*(Y[0]-Y[i]))));
    if(D.some(v=>v!==0n))assert.notEqual(sum(D),0n);
    total++;
  }
}
// Exact product identity for a high odd run followed by even and odd steps.
let checks=0;
for(let x0=2n**90n-1n;x0<2n**90n+199n;x0+=2n){
  let x=x0,p=1n,q=1n,u=1n,v=1n;
  for(let i=0;i<150;i++){
    if(x%2n){p*=3n*x+1n;q*=3n*x;x=(3n*x+1n)/2n;v*=3n}
    else x/=2n;
    u*=2n;
    if(i%10===9){assert.equal(u*x*q,v*x0*p);checks++}
  }
}
console.log({total,zero,nonzero,cancelled,checks});
