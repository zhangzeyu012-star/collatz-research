'use strict';
// Independent checks on actual odd inputs and the window editing rule.
const assert=require('node:assert/strict');
function odd(x){while(!(x%2))x/=2;return x;}
function S(x){return odd(3*x+1);}
function isA(x){
  let u=x+1;
  while(u%2===0)u=u/2*3;
  return u%4===3;
}
function root(x){while(!isA(x))x=odd(x-1);return x;}
let roots=0,cheap=0,maxCost=0;
for(let y=1;y<=200000;y+=2){
  let x=root(y),q=root(S(x));
  assert.equal(root(S(y)),q);
  if(y%8===5){
    const z=(y-1)/4;
    assert.equal(S(z),S(y));assert.equal(root(z),x);cheap++;
  }
  if(x!==y)continue;
  roots++;
  let a=1;
  while(3*x>2**a*q+(2**(a+a%2)-7)/3)a++;
  assert.equal(3*x,2**a*q+(2**(a+a%2)-7)/3);
  assert.equal(2**a*(9*q+7-(a%2?1:4)),3*(9*x+7));
  maxCost=Math.max(maxCost,a);
}
// Insert locally legal costs into the inverse map, test real Q paths if the
// congruence holds. Simultaneously check Q-block constants by full composition.
let instances=0,real=0;
for(const [s,f] of [['12122','01011'],['1212122','0101111'],['121212212122','010111101111']]){
  const d=s.length;
  for(let k=0;k<2**d;k++){
    let digits=Array.from(f,(c,i)=>k>>i&1);
    if(digits.some((x,i)=>x>Number(f[i])))continue;
    digits.push(0);
    const a=Array.from(s,(h,i)=>Number(h)+digits[i+1]-digits[i]);
    if(a.includes(0))continue;
    let B=0,C=0;
    for(const h of a){C=C*3+2**B*((2**(h+h%2)-7)/3);B+=h;}
    const m=3**d,D=2**B;
    let b=1;while(b*D%m!==1)b++;
    let z=((-C*b)%m+m)%m;if(!z)z=m;
    while(z%8!==1)z+=m;
    assert(isA(z)&&Number.isSafeInteger(D*z+C));
    let t=z;
    for(const h of a.slice().reverse()){
      const u=(2**h*t+(2**(h+h%2)-7)/3)/3;
      assert(Number.isSafeInteger(u)&&isA(u));
      assert.equal(root(S(u)),t);t=u;real++;
    }
    assert.equal(t,(D*z+C)/m);
    instances++;
  }
}
assert.equal(instances,320);
console.log({roots,cheap,maxCost,instances,real});
