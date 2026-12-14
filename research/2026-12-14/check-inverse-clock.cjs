// node check-inverse-clock.cjs
// Finite coefficient, telescoping and ordered-bin identities, no limit tests.
'use strict';
const assert = require('node:assert/strict');
const pow3 = i => 3n ** BigInt(i);
const max = 26, memo = new Map();
let coeff = 0, products = 0, checks = 0, chains = 0, sorted = 0;
// Each entry counts legal words at fixed total cost; multiply by 3^i/2^s for C_i(x;s).
function table(x,i) {
  const key=x+':'+i;
  if(memo.has(key)) return memo.get(key);
  const v = Array(max+1).fill(0n);
  if(i===0) v[0]=1n;
  else for(let s=i;s<=max;s++) v[s]=count(x,i,s);
  memo.set(key,v);return v;
}
const counts=new Map();
function count(x,i,s) {
  if(i===0)return s===0?1n:0n;
  if(i>s || x%3n===0n)return 0n;
  const key=x+':'+i+':'+s;
  if(counts.has(key))return counts.get(key);
  let ret=0n;
  for(let a=1;a<=s-i+1;a++){
    const z=(x<<BigInt(a))-1n;
    if(z%3n===0n)ret+=count(z/3n,i-1,s-a);
  }
  counts.set(key,ret);
  return ret;
}
function walk(x,h,cap,emit,s=0) {
  if(!h)return emit(x,s);
  for(let a=1;a<=cap-h+1;a++){
    const t=(x<<BigInt(a))-1n;
    if(t%3n===0n)walk(t/3n,h-1,cap-a,emit,s+a);
  }
}
function add(a,b,sign=1n){return a.map((v,i)=>v+sign*b[i]);}
function cost(a){let s=0n;return a.map(x=>{const t=s;s+=x;return t;});}
for(const root of [1n,5n,7n,11n,13n,17n,23n,85n]){
  for(const [h,l,lp] of [[1,1,1],[2,1,2],[3,2,2],[4,1,3]]){
    const via=Array(max+1).fill(0n);
    walk(root,h,max-lp,(z,s)=>{
      for(let t=lp;t<=max-s;t++){
        via[s+t]+=count(z,lp,t);products++;
      }
    });
    assert.deepEqual(via,table(root,h+lp));coeff+=via.length;
    // Signed E terms; arrays now store 2^s times coefficients.
    const C=i=>table(root,i).map(x=>x*pow3(i));
    let v=C(l);
    for(let i=l+1;i<=h+lp;i++){
      const e=add(C(i),cost(C(i-1)),-1n);
      v=add(cost(v),e);
    }
    assert.deepEqual(v,C(h+lp));
    // At a fixed total cost compare all inverse words with an independent
    // forward test on the affine candidate, computed by enumerating odd z.
    for(let t=h;t<=12;t++){
      let sum=0n;
      for(let z=1n;z<=(root<<BigInt(t))/pow3(h);z+=2n){
        let x=z,s=0;
        for(let i=0;i<h;i++){
          x=3n*x+1n;
          while(!(x&1n)){x>>=1n;s++;}
        }
        if(x===root&&s===t)sum++;
        checks++;
      }
      assert.equal(sum,count(root,h,t));
    }
  }
}
// Finite model: each edge cost <=8, mass multiplied by 2^(8*i).
function tree(x,h,s=0){
  if(!h)return [{z:x,s}];
  const out=[];
  for(let a=1;a<=8;a++){
    const z=(x<<BigInt(a))-1n;
    if(z%3n===0n)out.push(...tree(z/3n,h-1,s+a));
  }
  return out;
}
function mass(x,i){
  if(!i)return 1n;
  let total=0n;
  for(let a=1;a<=8;a++){
    const z=(x<<BigInt(a))-1n;
    if(z%3n===0n)total+=(3n*mass(z/3n,i-1))<<BigInt(8-a);
  }
  return total;
}
function block(x,h,l){
  const list=tree(x,h).map(({z,s})=>({z,s,f:mass(z,l),w:pow3(h)<<BigInt(8*h-s)}));
  const total=list.reduce((a,v)=>a+v.f*v.w,0n);
  assert.equal(total,mass(x,h+l));
  return [list.filter(v=>v.f>0n),total];
}
for(const a of [1n,5n,7n,11n]){
  const [xs,A]=block(a,2,1);
  for(const x of xs){
    const [ys,B]=block(x.z,3,2);
    for(const y of ys){
      let d1=1n,d2=1n,z=y.z;
      for(let i=0;i<5;i++){
        d1*=3n*z;d2*=3n*z+1n;
        z=3n*z+1n;
        while(!(z&1n))z>>=1n;
        if(i===2)assert.equal(z,x.z);
      }
      assert.equal(z,a);
      // Q = a/y * exp(-Delta) * D_2(y)*D_1(x)/(D_3(a)*D_5(x)).
      const lhs=x.w*x.f*y.w*y.f*mass(a,3)*mass(x.z,5)*d2*y.z;
      const rhs=(a*d1*mass(y.z,2)*mass(x.z,1)*A*B)<<40n;
      assert.equal(lhs,rhs);assert.ok(A>0n&&B>0n);chains++;
    }
  }
}
// Exhaust all small integer bin masses, and check both marginals and
// the exact positive-shift mass of the cyclic permutation.
for(let n=1;n<=6;n++)for(let x=1;x<6**n;x++){
  const a=Array.from({length:n},(_,i)=>Math.floor(x/6**i)%6);
  const ts=a.flatMap((v,t)=>Array(v).fill(t)), m=Math.max(...a);
  const target=Array(n).fill(0);
  let ok=0;
  ts.forEach((t,i)=>{
    const s=ts[(i+m)%ts.length];target[s]++;
    if(s>t)ok++;
  });
  assert.deepEqual(target,a);assert.equal(ok,ts.length-m);sorted++;
}
console.log({coeff,products,checks,chains,sorted});
