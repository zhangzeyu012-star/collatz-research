// Independent checks on odd integers, using exact BigInt arithmetic.
'use strict';
const assert=require('node:assert/strict');
const two=d=>1n<<BigInt(d);
const ord=n=>{assert(n>0n);return (n&-n).toString(2).length-1};
const odd=n=>n/(n&-n);
const S=n=>odd(3n*n+1n);
const b=n=>ord(3n*n+1n);
const isA=n=>((odd(n+1n)*((ord(n+1n)&1)?3n:1n))%4n===3n);
function decompose(n){
  let d=0;
  while(!isA(n)){
    d+=ord(n-1n);
    n=odd(n-1n);
  }
  return [n,d];
}
const R=n=>decompose(n)[0];
const Q=n=>R(S(n));
const G=n=>n%3n===2n && isA(n)?3n*n+2n:S(n);
const phi=n=>odd(9n*n+7n);
const lift=(x,d)=>two(d)*x+(two(d+(d%2))-1n)/3n;
const z=x=>9n*x+7n;
const cost=(x,y)=>{
  // Determine the cost from the affine branch without using d or b.
  for(let a=1;a<=256;a++){
    const c=(two(a+(a%2))-7n)/3n;
    if(3n*x===two(a)*y+c)return a;
  }
  throw Error('missing branch');
};
let count=0,maxS=0,maxD=0,maxA=0;
function check(n){
  const [x,d]=decompose(n);
  const y=Q(x),s=ord(x+1n),a=cost(x,y);
  assert.equal(lift(x,d),n);
  assert.equal(S(n),d%2?3n*x+2n:S(x));
  assert.equal(R(S(n)),y);
  assert.equal(R(G(n)),y);
  assert.equal(G(S(n)),phi(x));
  assert.equal(G(G(n)),phi(x));
  assert.equal(R(phi(x)),Q(y));
  const [x1,d1]=decompose(S(n));
  assert.equal(x1,y);
  assert.equal(b(n),a+d-d1);
  assert.equal(two(a)*(z(y)-(a%2?1n:4n)),3n*z(x));
  let u=n,v=x,delta=0;
  for(let i=0;i<=s;i++){
    delta+=b(u)-b(v);u=S(u);v=S(v);
  }
  assert.equal(u,v);assert.equal(delta,d);
  count++;maxD=Math.max(maxD,d);maxS=Math.max(maxS,s);maxA=Math.max(maxA,a);
}
for(let n=1n;n<200001n;n+=2n)check(n);
for(const s of [1,2,10,41,128,255]){
  const x=two(s)*(s%2?1n:3n)-1n;
  for(const d of [0,1,2,5,61,128,257,512,1025])check(lift(x,d));
}
for(let a=1;a<=192;a++){
  for(let y=1n;y<50n;y+=2n){
    if(!isA(y))continue;
    const p=two(a)*y+(two(a+(a%2))-7n)/3n;
    if(p%3n)continue;
    check(p/3n);break;
  }
}
console.log({count,maxS,maxD,maxA});
