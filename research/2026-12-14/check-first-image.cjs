'use strict';
// Finite checks for the distinct first-exit image, shortened T map.
const assert=require('node:assert/strict');
const T=x=>x%2?(3*x+1)/2:x/2;
const max=20;
const p3=Array.from({length:max+1},(_,i)=>3**i);
const p2=Array.from({length:max+1},(_,i)=>2**i);
const words=[];
function visit(i,d,r,M,S,bits){
  if(i && S>1)words.push({i,d,r,M,S,bits});
  if(i===max)return;
  for(const a of [0,1]){
    const t=a?1.5:0.5,j=d+a;
    if(M*t<1)continue;
    let R=a?3*r+1:r;
    if(R%2)R+=p3[j];
    visit(i+1,j,R/2,M*t,Math.min(t,S*t),2*bits+a);
  }
}
visit(0,0,0,1,Infinity,0);
words.sort((a,b)=>a.d-b.d);
// A cylinder can overlap only a previously seen ancestor or itself.
// Use a single integer key for each node in the ternary tree.
const key=(d,r)=>p3[d]+r;
function average(ws,bound,base){
  const best=new Map();
  let result=0;
  for(const w of ws){
    const B=bound(w);
    if(B<=base)continue;
    let D=base;
    for(let d=w.d;d>=1;d--){
      const z=best.get(key(d,w.r%p3[d]));
      if(z!==undefined){D=z;break;}
    }
    if(B>D){
      result+=(B-D)/p3[w.d];
      best.set(key(w.d,w.r),B);
    }
  }
  return result;
}
const g=(ws,v)=>average(ws,w=>Math.min(w.M*v,w.S),1);
function constant(ws){
  const us=[...new Set([1,1.5,...ws.map(w=>w.S)])].sort((a,b)=>a-b);
  let c=0;
  for(let i=1;i<us.length;i++){
    const u=us[i-1];
    c+=Math.log(us[i]/u)*average(ws,w=>w.S>u?w.M:0,0);
  }
  return c;
}
// Exact lower/upper bounds. All multipliers and suffix minima are
// dyadics with numerator <=3^20 and denominator dividing 2^20.
const Q=1n<<80n;
function logBounds(x,y){
  const a=BigInt(x*p2[max]),b=BigInt(y*p2[max]);
  assert(a>=b&&2n*a<=3n*b);
  const p=a-b,q=a+b;
  let lo=0n;
  for(let j=1n;j<48n;j+=2n)lo+=2n*Q*p**j/(j*q**j);
  // 24 terms rounded down; tail <=3*(1/5)^49 < 1/Q.
  return [lo,lo+25n];
}
function certify(ws){
  const den=6n**BigInt(max);
  let bl=0n,bu=0n,cl=0n,cu=0n;
  for(const w of ws){
    const [a,b]=logBounds(w.S,1);
    cl+=a*(den/BigInt(p2[w.i]));cu+=b*(den/BigInt(p2[w.i]));
  }
  const us=[...new Set([1,1.5,...ws.map(w=>w.S)])].sort((a,b)=>a-b);
  for(let i=1;i<us.length;i++){
    const best=new Map();
    let total=0n;
    for(const w of ws){
      if(w.S<us[i])continue;
      let D=0;
      for(let d=w.d;d>=1;d--){
        const u=best.get(key(d,w.r%p3[d]));
        if(u!==undefined){D=u;break;}
      }
      if(w.M>D){
        total+=BigInt((w.M-D)*p2[max])*BigInt(p3[max-w.d]);
        best.set(key(w.d,w.r),w.M);
      }
    }
    const [a,b]=logBounds(us[i],us[i-1]);
    bl+=a*total;bu+=b*total;
  }
  const one=Q*den;
  assert(bl*100000000n>28153395n*one);
  assert(bu*100000000n<28153396n*one);
  assert(cl*100000000n>45863429n*one&&cu*100000000n<45863430n*one);
  // B <= B_20 + (C-C_20)/3, with the independently bounded C.
  assert((3n*bu-cl)*100000000n+46613771n*one<3n*28403510n*one);
}
certify(words);
function checkSmall(ws,n){
  for(const v of [1,3/4,1/2,1/4,1/8]){
    const bound=new Float64Array(p3[n]).fill(1);
    for(const w of ws){
      for(let y=w.r;y<p3[n];y+=p3[w.d])
        bound[y]=Math.max(bound[y],Math.min(w.S,w.M*v));
    }
    const sum=bound.reduce((s,x)=>s+x-1,0);
    assert(Math.abs(sum/p3[n]-g(ws,v))<1e-12);
  }
  // Independent enumeration of every real input in a complete residue system.
  const found=new Set();
  for(let x=1;x<=p2[n];x++){
    let z=x,m=1,s=Infinity,bits=0,d=0;
    for(let i=1;i<=n;i++){
      bits=2*bits+z%2;d+=z%2;
      const t=z%2?1.5:0.5;
      m*=t;s=Math.min(t,s*t);z=T(z);
      if(m<1)break;
      if(s>1)found.add(i+','+bits+','+z%p3[d]);
    }
  }
  assert.deepEqual(found,new Set(ws.map(w=>w.i+','+w.bits+','+w.r)));
}
for(const n of [4,8,12,16,20]){
  const ws=words.filter(w=>w.i<=n);
  assert.equal(g(ws,1),1/6);
  if(n<=12)checkSmall(ws,n);
  const C=ws.reduce((v,w)=>v+Math.log(w.S)/p2[w.i],0),B=constant(ws);
  console.log({n,words:ws.length,B,C,Bupper:B+(.46613771-C)/3,g:[.5,.25,.125].map(v=>g(ws,v))});
}
function real(Y){
  // Give each x the first exit of its orbit. Reuse the resolved smaller
  // inputs. Explicit repeats inside [1,Y) have zero exit.
  const exit=new Int32Array(Y),first=new Map();
  for(let x=1;x<Y;x++){
    const seen=new Set();
    let t=x;
    while(t>=x&&t<Y&&!seen.has(t)){seen.add(t);t=T(t);}
    const y=exit[x]=t>=Y?t:t<x?exit[t]:0;
    if(y&&!first.has(y))first.set(y,x);
  }
  const counts=[0,0,0,0];
  let mass=0,lo=0n;
  for(const [y,x] of first){
    assert(y>=Y && y<1.5*Y && y%3===2);
    let t=x;
    do{t=T(t);assert(t>=x);}while(t<Y);
    assert.equal(y,t);
    for(let j=0;j<4;j++)if(x*p2[j]<=Y)counts[j]++;
    mass+=1/x;lo+=Q/BigInt(x);
  }
  let total=0;
  for(let y=Y;y<1.5*Y;y++)if(y%3===2)total++;
  assert.equal(total,first.size);
  const hi=lo+BigInt(first.size);
  const sign=lo*100000000n>28403510n*Q?'above':hi*100000000n<28153395n*Q?'below':'undetermined';
  console.log({Y,counts,mass,sign});
}
for(const n of [8,12,13,16,17,20])real(p2[n]);
