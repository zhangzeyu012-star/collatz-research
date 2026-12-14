// Exact finite tests of the ternary competition argument.
// The cutoff in this file is NOT used as an infinite certificate.
'use strict';
const assert=require('node:assert/strict');
const p2=i=>1n<<BigInt(i),p3=i=>3n**BigInt(i);
const mod=(x,m)=>(x%m+m)%m;
const b=a=>((3n-p2(a%2))*p2(a)-2n)/3n;
const c=a=>(p2(a+a%2)-7n)/3n;
const K=9,M=3**K;
const bad=new Uint8Array(M);
let visited=0,prefixes=0,crossings=0,failures=0,mixed=0,pure=0,forcedLarge=0;
function record(x,d,r,j){
  ++failures;
  if(r>0 && j>0)++mixed;
  if(r>0 && j===0)++pure;
  assert(d>0);
  assert(mod(x-1n,p3(d))!==0n);
  for(let i=Number(mod(x,p3(d)));i<M;i+=3**d)bad[i]=1;
}
function prefix(w){
  prefixes++;
  const r=w.length,j=w.split('2').length-1,A=r+j,den=p2(A);
  // P_w(2) in translated coordinates. The variable x starts at 1.
  let num=2n,total=0;
  for(const digit of w){
    const a=Number(digit);
    num=3n*num+b(a)*p2(total);
    total+=a;
  }
  assert.equal(total,A);
  assert((num-2n*p3(r))*100n<p3(r));
  if(r)assert(5n*den<4n*p3(r));
  // Force a single very large cost crossing on both formal seeds.
  for(const seed of (w.includes('2')&&w.indexOf('2')<20?[1n]:[1n,7n])){
    const T=num+(seed-1n)*p3(r);
    for(let a=A+7;a<=A+18;a++){
      const top=p2(a)*T-b(a)*den;
      if(top%3n!==0n)continue;
      assert(top%(6n*den)===0n);
      assert(top>=6n*den);
      if(seed===7n)assert(top>54n*den);
      forcedLarge++;
    }
  }
  let cap=0;
  while(4n*p2(r+K+cap+1)<=5n*den*p3(K))cap++;
  function dfs(n,l,aSum,x){
    ++visited;
    const d=Math.max(0,l-r);
    if(x===1n && aSum>=A) {
      ++crossings;
      assert(n>=2n*den && n%(2n*den)===0n);
    }
    if(l>0 && 4n*p2(aSum)*p3(r)<=5n*den*p3(l)){
      record(x,d,r,j);
      if(!w.includes('2')||w.indexOf('2')>=20)assert(mod(x-7n,p3(d))!==0n);
    }
    if(l===r+K)return;
    for(let a=1;aSum-l+a-1<=cap;a++){
      // A common last letter can be removed from the first failure.
      if(l===0 && r>0 && a===Number(w[r-1]))continue;
      const choices=l<r?1:3;
      for(let t=0;t<choices;t++){
        const newNum=p2(a)*(n+BigInt(t)*p2(aSum))-b(a)*den;
        if(newNum%3n)continue;
        dfs(newNum/3n,l+1,aSum+a,x+BigInt(t)*p3(d));
      }
    }
  }
  dfs(num,0,0,1n);
}
// Check the stronger point x=1 with smaller gaps, too.
const done=new Set(['']);
prefix('');
for(const scale of [12,60])for(let mask=0;mask<8;mask++){
  let w='';
  for(let j=1;j<=3;j++)w+='1'.repeat(scale*j+((mask>>(j-1))&1))+'2';
  w+='111';
  for(let i=1;i<=w.length;i++){
    const t=w.slice(0,i);
    if(!done.has(t)){done.add(t);prefix(t);}
  }
}
assert.equal(bad[1],0);
console.log({prefixes,visited,crossings,failures,mixed,pure,K,survivors:M-bad.reduce((x,y)=>x+y),M});
// Compare a separate direct modular inverse search with the lifted one
// for the empty word and initial runs of ones.
function direct(k,r,x){
  let y=BigInt(x);
  const m=p3(k+r);
  for(let i=0;i<r;i++){
    y=3n*y+1n;
    y=((y+y%2n*m)/2n)%m;
  }
  function go(t,l,aSum){
    if(l>0 && 4n*p2(aSum)*p3(r)<=5n*p2(r)*p3(l))return true;
    if(l===r+k)return false;
    for(let a=1;4n*p2(aSum+a+r+k-l-1)<=5n*p2(r)*p3(k);a++){
      if(l===0&&r>0&&a===1)continue;
      const u=p2(a)*t+c(a);
      if(u%3n===0n && go(u/3n,l+1,aSum+a))return true;
    }
    return false;
  }
  return go(y,0,0);
}
let hit=0;
for(let x=0;x<M;x++){
  if(direct(K,0,x)||direct(K,1,x)||direct(K,2,x)||direct(K,3,x)){
    hit++;assert.equal(bad[x],1);
  }
}
console.log({directHits:hit});
// Rational union bounds. Sum_j (20j+2)*2^(-17j).
const R=2n**17n;
const mixedNum=75n*(20n*R+2n*(R-1n)),mixedDen=16n*(R-1n)**2n;
assert(1000n*mixedNum<mixedDen);
const D=6144n;
const remaining=D-D/3n-25n*(D/64n)-625n;
assert(6n*(remaining*mixedDen-mixedNum*D)>D*mixedDen);
console.log({lowerBound:Number(remaining)/Number(D)-Number(mixedNum)/Number(mixedDen)});
// Exhaust the positive even transitions from all possible endpoints.
const stack=new Set([2n,4n,6n,8n,10n]);
const edges=[];
for(const x of stack){
  for(let a=1;p2(a)<=3n*x;a++){
    const v=3n*x+b(a);
    if(v%(2n*p2(a)))continue;
    const y=v/p2(a);
    assert(y<=18n);
    stack.add(y);edges.push([Number(x),a,Number(y)]);
  }
}
assert.equal(stack.size,8);
assert.deepEqual(edges.filter(e=>e[2]===8),[[10,2,8]]);
assert(!edges.some(e=>e[2]===10));
console.log({forcedLarge,edges});
// Construct a subcylinder of relative inverse multiplier <1/100 in
// each specified residue class, imposing a real first block 1^6 2.
let holes=0;
for(let k=0;k<=7;k++){
  let d=0;
  while(100n*p2(d+3*k)>=p3(k+d))d++;
  for(let y0=0n;y0<p3(k);y0++){
    let val=y0,cost=0;
    const reverse=[];
    for(let i=0;i<k;i++){
      const a=[3,2,1][Number(mod(val,3n))];
      const top=p2(a)*val+c(a);
      assert(top%3n===0n);val=top/3n;reverse.push(a);cost+=a;
    }
    // F_b(y0+3^k*l)=val+2^cost*l must be -1 mod 3^d.
    let l=mod(-1n-val,p3(d));
    for(let i=0;i<cost;i++)l=(l+l%2n*p3(d))/2n;
    let x=y0+p3(k)*l;
    // For the prescribed block the next root is 1 mod 8 exactly
    // when [3^7(x+1)+128]/256 is 2 mod 8.
    const step=p3(k+d);
    while((p3(7)*(x+1n)+128n)%2048n!==512n)x+=step;
    assert(mod(x,p3(k))===y0);
    let z=x;
    for(const a of reverse.concat(Array(d).fill(1))){
      const top=p2(a)*z+c(a);
      assert.equal(top%3n,0n);z=top/3n;
      assert(z>0n && z%2n===1n);
    }
    assert(100n*(z+1n)<x+1n);holes++;
  }
}
console.log({holes});
