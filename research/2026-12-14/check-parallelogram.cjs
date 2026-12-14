'use strict';
// Finite checks of identities only. No cycle or asymptotic assertion is tested.
const assert=require('node:assert/strict');
let tuples=0,rectangles=0,rejected=0,polynomials=0,sums=0;
const pairs=[[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]];
const coeff=[1,-1,-1,1];
function permute(v,fn,r=[]){
  if(!v.length)return fn(r);
  v.forEach((x,i)=>permute(v.filter((_,j)=>i!==j),fn,[...r,x]));
}
// All offsets include 0. D is the prefix sum of a word of costs 1,2,3.
for(let word=0;word<3**6;word++){
  let w=word,D=[0];
  for(let j=0;j<6;j++){D.push(D.at(-1)+1+(w%3));w=Math.floor(w/3);}
  for(let a=1;a<=4;a++)for(let b=a+1;b<=5;b++)for(let c=b+1;c<=6;c++){
    if(a*D[b]===b*D[a]&&b*D[c]===c*D[b])continue;
    permute([0,a,b,c],ix=>{
      tuples++;
      const y=ix.map(i=>D[i]);
      const par=pairs.map(([[s,t],[p,q]])=>(ix[t]-ix[s])*(y[q]-y[p])===(ix[q]-ix[p])*(y[t]-y[s]));
      if(par.filter(Boolean).length<2)return;
      assert.equal(par.filter(Boolean).length,2);
      const other=par.indexOf(false);
      const [[i,j],[k,l]]=pairs[other];
      for(const v of [ix,y])assert.equal(v[i]+v[j],v[k]+v[l]);
      if(other===2){
        assert.equal(ix.reduce((u,x,k)=>u+x*coeff[k],0),0);
        assert.equal(y.reduce((u,x,k)=>u+x*coeff[k],0),0);
        rectangles++;
      }else{
        // Same-sign sides. Match i -> l and k -> j by equal time and D shifts.
        const [i,j,k,l]=other===0?[0,1,2,3]:[0,2,1,3];
        for(const v of [ix,y])assert.equal(v[l]-v[i],v[j]-v[k]);
        assert(coeff[i]===coeff[l]&&coeff[k]===coeff[j]&&coeff[k]===-coeff[i]);
        rejected++;
      }
    });
  }
}
// For co-linear offsets m, verify gcd(F,G) divides (T-1)^2 H.
// Over F_1000003 the polynomial arithmetic stays exact in JS safe integers.
const p=1000003,mod=x=>((x%p)+p)%p;
function inv(a){
  let b=p-2,v=1;
  while(b){if(b%2)v=mod(v*a);a=mod(a*a);b>>=1;}
  return v;
}
function trim(a){while(a.length&&!a.at(-1))a.pop();return a;}
function rem(a,b){
  a=a.slice();const z=inv(b.at(-1));
  while(a.length>=b.length){
    const t=mod(a.at(-1)*z),n=a.length-b.length;
    for(let i=0;i<b.length;i++)a[n+i]=mod(a[n+i]-t*b[i]);
    trim(a);
  }
  return a;
}
function gcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];return a;}
function mul(a,b){
  const c=Array(a.length+b.length-1).fill(0);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=mod(c[i+j]+a[i]*b[j]);
  return trim(c);
}
for(let a=0;a<=16;a++)for(let b=1;b<=16;b++)for(let c=b;c<=16;c++){
  if(a===b||a===c)continue;
  const F=Array(17).fill(0); F[0]++; F[a]++; F[b]--; F[c]--;
  const deg=[...new Set([a,b,c])].filter(Boolean);
  let H=[1],G=[1];
  for(const d of deg){
    const h=Array(2*d).fill(1);
    H=mul(H,h);G=mul(G,mul(h,[1,-1]));
  }
  assert(a!==b+c||a*a!==b*b+c*c);
  for(let q=1;q<=4;q++)for(let h=q;h<=2*q;h++){
    const m=Math.max(a,b,c);
    const v=i=>2n**BigInt(i*h)*3n**BigInt((m-i)*q);
    assert(v(0)+v(a)!==v(b)+v(c));
  }
  assert(!rem(mul(H,[1,-2,1]),gcd(trim(F.map(mod)),G)).length);
  polynomials++;
}
// Telescoping on a general array, with independent time steps and weights.
const V=Array.from({length:500},(_,i)=>BigInt((i**3+57*i+11)%631));
for(let a=1;a<9;a++)for(let b=1;b<9;b++)for(let u=1;u<=9;u++)for(let w=1;w<=9;w++){
  const h=BigInt(2*a-1),k=BigInt(2*b);
  const z=(i,j)=>V[3+i*a+j*b]<< (h*BigInt(i)+k*BigInt(j));
  let total=0n;
  for(let i=0;i<u;i++)for(let j=0;j<w;j++)total+=z(i,j)-z(i+1,j)-z(i,j+1)+z(i+1,j+1);
  assert.equal(total,z(0,0)-z(u,0)-z(0,w)+z(u,w));sums++;
}
assert(rectangles>0&&rejected===2*rectangles);
console.log({tuples,rectangles,rejected,polynomials,sums});
