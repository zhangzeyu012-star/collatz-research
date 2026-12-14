// Exact arithmetic sanity checks. Does not test the asymptotic conclusion.
'use strict';
const assert = require('node:assert/strict');
const two = n => 1n << BigInt(n);
const three = n => 3n ** BigInt(n);
function affine(w) {
  let a=1n,b=0n,d=1n;
  for (const t of w) {
    if(t==='1'){a*=3n; b=3n*b+d;}
    d*=2n;
  }
  return {a,b,d};
}
// Return the least positive start for w and the trajectory including its endpoint.
function realize(w) {
  let x=0n,y=0n,q=1n,m=1n;
  for(const t of w) {
    if ((y&1n)!==BigInt(t)) { x+=m; y+=q; }
    if(t==='1') {y=(3n*y+1n)/2n;q*=3n;} else y/=2n;
    m*=2n;
  }
  if(x===0n){x=m;y+=q;}
  const path=[x];
  for(const t of w){
    const v=path.at(-1);
    assert.equal(v%2n,BigInt(t));
    path.push(v%2n?(3n*v+1n)/2n:v/2n);
  }
  assert.equal(path.at(-1),y);
  return path;
}
function checkBlocks(blocks) {
  const word=blocks.map(([p,e])=>p.repeat(e)).join('');
  const path=realize(word);
  const distinct=new Set(path.slice(0,-1)).size===word.length;
  let i=0,u=1n,v=1n;
  let l=0n,r=1n,prevNum=0n,prevDen=1n;
  for(const [p,e] of blocks){
    const {a,b,d}=affine(p);
    const f=d-a;
    const z=path[i],t=path[i+p.length*e];
    const A=a**BigInt(e),D=d**BigInt(e);
    assert.equal(A*(z*f-b),D*(t*f-b));
    if(distinct){
      assert(D<(z+1n)*three(p.length));
      if(e>=2) {
        const delta=path[i+p.length]-z;
        assert(delta!==0n && delta%two((e-1)*p.length)===0n);
      }
    }
    if(!i) {l=z*f-b;r=f;}
    else {
      l=l*v*prevDen*f+r*u*(prevNum*f-b*prevDen);
      r=r*v*prevDen*f;
    }
    i+=e*p.length;u*=D;v*=A;prevNum=b;prevDen=f;
  }
  assert.equal(l*v*prevDen,r*u*(path[i]*prevDen-prevNum));
}
const templates=[];
for(let j=1;j<=4;++j)
  for(let h=0;h<2**j;++h) templates.push(h.toString(2).padStart(j,'0'));
let cases=0;
for(const p of templates) for(const q of templates)
  for(let e=1;e<=5;++e) for(let f=1;f<=4;++f) {
    checkBlocks([[p,e],['0',1],[q,f]]);++cases;
  }
console.log('Checked exact block formulas on',cases,'decompositions.');
let t='0110';
for(let j=0;j<10;++j){
  const w=Array.from(t,s=>s==='0'?'1110':'1101').join('');
  const h=4*2**j;
  assert.equal(w.slice(h,2*h),w.slice(2*h,3*h));
  const path=realize(w);
  let u=1n,v=1n;
  for(const bit of w){u*=bit==='1'?3n:1n;v*=2n;assert(u>v);}
  const diff=path[2*h]-path[h];
  assert(diff>0n && diff%two(h)===0n);
  t=Array.from(t,s=>s==='0'?'01':'10').join('');
}
console.log('Checked 10 coded Thue-Morse prefixes through 8192 bits.');
function odd(n) {
  assert(n>0n);
  while(n%2n===0n) n/=2n;
  return n;
}
function isA(n) {
  let q=n+1n,sign=1n;
  while(q%2n===0n){q/=2n;sign=4n-sign;}
  return sign*q%4n===3n;
}
function directQ(n) {
  let v=odd(3n*n+1n);
  while(!isA(v))v=odd(v-1n);
  return v;
}
const maps={O:[3n,3n],L:[3n,7n],H:[1n,0n],E:[1n,-2n],D:[1n,-4n]};
let total=0;
for(let a=1;a<=64;++a) {
  const code=a===1?'O':'L'+'H'.repeat(a-2)+(a%2?'D':'E');
  const c=(two(a+(a%2))-7n)/3n;
  let hits=0;
  for(let y=1n;y<2000n;y+=2n) {
    if(!isA(y))continue;
    const num=two(a)*y+c;
    if(num%3n!==0n)continue;
    const x=num/3n;
    assert(isA(x));
    assert.equal(directQ(x),y);
    let z=3n*x;
    for(const letter of code){
      const [scale,bias]=maps[letter];
      const t=scale*z+bias;
      assert(t>0n && t%2n===0n);
      z=t/2n;
    }
    assert.equal(z,3n*y);
    ++hits;
  }
  assert(hits>0);
  total+=hits;
}
console.log('Checked',total,'Q branches with costs 1..64 against direct root compression.');
