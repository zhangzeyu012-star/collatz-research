// node check-optimal.cjs. Finite arithmetic checks only.
'use strict';
const assert=require('node:assert/strict');
const two=i=>1n<<BigInt(i), three=i=>3n**BigInt(i);
const mod=(a,m)=>((a%m)+m)%m;
const c=a=>(two(a+(a%2))-7n)/3n;
function isA(x){
  let v=x+1n, p=1n;
  while(!(v&1n)){v>>=1n;p=-p;}
  return x>0n&&mod(v*p,4n)===3n;
}
function q(x){
  let n=3n*x+1n;
  for(;;) {
    while(!(n&1n))n>>=1n;
    if(isA(n))return n;
    --n;
  }
}
function residue(w,K) {
  const m=three(w.length+K);
  let y=1n;
  for(const letter of w) {
    y=3n*y+1n;
    for(let j=0;j<Number(letter);++j)y=(y+(y%2n)*m)/2n;
    y%=m;
  }
  return [y,m];
}
function realize(w,K,y){
  const path=[y];
  for(const letter of [...w].reverse()){
    const a=Number(letter);
    const z=two(a)*y-1n;
    assert.equal(z%3n,0n);
    const x=z/3n;
    assert(isA(x));
    assert.equal(q(x),y);
    y=x;path.push(x);
  }
  assert(y>1n && (y-1n)%three(K)===0n);
  return path.reverse();
}
let visited=0, comparisons=0, prefixes=0;
function test(w,K,path) {
  const x=path[0];
  for(let r=0;r<=w.length;++r){
    const prefix=w.slice(0,r);
    const j=prefix.split('2').length-1;
    const cap=K+2*j;
    if(r)assert(path[r]>x && three(r)>two(r+j));
    let matches=0;
    function visit(z,l,e,same){
      ++visited;
      if(same && l===r){assert.equal(z,x);++matches;}
      else {
        ++comparisons;
        assert(z>x);
        assert(two(l+e)*three(r)>two(r+j)*three(l));
      }
      if(l>=r+K)return;
      for(let a=1;e+a-1<=cap;++a) {
        const u=two(a)*z+c(a);
        if(u%3n)continue;
        visit(u/3n,l+1,e+a-1,same && a===Number(prefix[r-1-l]));
      }
    }
    visit(path[r],0,0,true);
    assert.equal(matches,1);++prefixes;
  }
}
for(let K=0;K<=5;K++){
  for(let extra=0;extra<3;extra++){
    let w='';
    for(let j=1;j<=4;++j)w+='1'.repeat(6*j+3*K+extra)+'2';
    w+='1111';
    const [a,m]=residue(w,K);
    let y=a;
    while(y%8n!==1n)y+=m;
    y+=8n*m;
    test(w,K,realize(w,K,y));
  }
}
console.log({prefixes,visited,comparisons});
for(const K of [0,1]){
  const w='1'.repeat(6+3*K)+'2';
  const [a,m]=residue(w,K);
  let t=0n,rem=1n;
  while(((16n*rem-7n)/9n)%m!==a) {
    rem=(rem*64n)%(9n*m);
    ++t;assert(t<m);
  }
  const y=(16n*two(6n*t)-7n)/9n;
  const path=realize(w,K,y);
  // Independent direct check of the potentially very long root compression
  // by taking the odd part in one operation.
  let z=3n*y+1n;
  while(true){
    z/=z&(-z);
    if(isA(z))break;
    z-=1n;
  }
  assert.equal(z,1n);
  test(w,K,path);
  console.log({K,w,t,startBits:path[0].toString(2).length,final:z});
}
