'use strict';
const assert = require('node:assert/strict');
const depth = 6, X = 65536, scale = 1n << 96n;
const four = a => 1n << BigInt(2*a);
function next(x) {
  let y = 3*x+1, a=0;
  assert(Number.isSafeInteger(y));
  while(y%2===0) { y/=2; ++a; }
  return [y,a];
}
// p=3/4. Return a common denominator and all numerators.
function lift({d,t}) {
  const q=3*t.length, h=2*t.length, u=[];
  const D=d*(four(h)-1n);
  for(let y=0;y<q;y++){
    let z=0n, r=y;
    for(let j=0;j<h;j++){
      z=4n*z+(r%3===2 ? 3n*t[((2*r-1)/3)%t.length] : 0n);
      r=2*r%q;
    }
    assert.equal(r,y);
    u.push(z);
  }
  assert.equal(u.reduce((a,b)=>a+b),D);
  for(let y=0;y<q;y++){
    const term=y%3===2 ? 3n*t[((2*y-1)/3)%t.length]*(D/d) : 0n;
    assert.equal(4n*u[y],term+u[2*y%q]);
  }
  for(let i=0;i<t.length;i++)
    assert.equal(u[i]+u[i+t.length]+u[i+2*t.length],(D/d)*t[i]);
  return {d:D,t:u};
}
const rows=Array.from({length:depth+1},()=>new Map());
// Exact forward totals before division by y^2, with denominator 4^64.
for(let x=1;x<=X;x+=2){
  let y=x, A=0, r=0n;
  for(let b=0;b<=depth;b++){
    const q=3n**BigInt(b);
    assert(A<=64);
    assert.equal((1n<<BigInt(A))*BigInt(y),q*BigInt(x)+r);
    const row=rows[b];
    row.set(y,(row.get(y)||0n)+q*q*four(64-A));
    r=3n*r+(1n<<BigInt(A));
    let a;
    [y,a]=next(y); A+=a;
  }
}
const ceilLog = y => y===1 ? 0 : (y-1).toString(2).length;
const show = n => (Number(n)/Number(scale)).toFixed(10);
let law={d:1n,t:[1n]};
let previous=null;
console.log('b endpoints lower_B upper_B seen_gap dyadic_finite E_finite');
for(let b=0;b<=depth;b++){
  if(b)law=lift(law);
  const {d,t}=law, q=t.length, row=rows[b];
  let upperGap=0n,lower=0n,H=0n,Ulow=0n,dyadicForward=0n,dyadicGap=0n;
  // Common denominator 4^(64+32) for the forward dyadic test.
  let hNum=0n,uNum=0n;
  for(const [y,v] of row){
    const y2=BigInt(y)**2n, dy=four(ceilLog(y));
    assert(ceilLog(y)<=32);
    const exact=v*four(32-ceilLog(y));
    hNum+=exact;
    if(3*y<2**(ceilLog(y)+1))uNum+=exact;
    const gap=BigInt(q)*t[y%q]*four(64)-d*v;
    assert(gap>=0n);
    upperGap+=scale*gap/(d*four(64)*y2)+1n;
    lower+=scale*v/(four(64)*y2);
    dyadicForward+=scale*v/(four(64)*dy);
    dyadicGap+=scale*gap/(d*four(64)*dy)+1n;
  }
  if(previous!==null)assert.equal(16n*hNum,previous);
  previous=9n*hNum+27n*uNum;
  assert(upperGap*BigInt(X)<scale);
  assert(dyadicGap<=upperGap);
  // The unobserved rows also fit the 1/X bound. Bound the infinite sum
  // over all odd y by summing explicitly up to an even cutoff U and using
  // one representative of each class per block of length 2q afterwards.
  const U=18*X;
  let total=0n, allH=0n;
  for(let y=1;y<U;y+=2){
    const n=scale*BigInt(q)*t[y%q];
    total+=n/(d*BigInt(y)**2n);
    const term=n/(d*four(ceilLog(y)));
    allH+=term;
    if(y<2*q){
      H+=term;
      if(3*y<2**(ceilLog(y)+1))Ulow+=term;
    }
  }
  const tail=scale*BigInt(q)/BigInt(U)**2n+scale/(2n*BigInt(U))+2n;
  const upper=total+BigInt(U/2)+tail;
  assert(total>=lower);
  assert((upper-lower)*BigInt(X)<scale);
  assert(allH>=dyadicForward);
  assert((allH+BigInt(U/2)+tail-dyadicForward)*BigInt(X)<scale);
  assert((allH+BigInt(U/2)+tail-H)*BigInt(q)<scale/2n);
  console.log(b,row.size,show(lower),show(upper),show(upperGap),show(H),show(27n*Ulow-7n*H));
}
// Killed at 1. Count losses for the paths starting at x<=4095.
// Check that summing over all numbers of losses gives the ordinary mass,
// and that the no-loss term agrees with the energy formula.
let count=0;
for(let x=3;x<=4095;x+=2){
  let y=x, A=0, p=[1n], d=1n;
  for(let b=1;b<=16 && y!==1;b++){
    const num=BigInt(3*y)**2n, den=BigInt(3*y+1)**2n;
    p.push(0n);
    for(let j=b;j>=0;j--)p[j]=p[j]*num+(j?p[j-1]*(den-num):0n);
    d*=den;
    let a;
    [y,a]=next(y);A+=a;
    assert.equal(p.reduce((u,v)=>u+v),d);
    assert.equal(p[0]*four(A)*BigInt(y)**2n,d*9n**BigInt(b)*BigInt(x)**2n);
    ++count;
  }
}
console.log('exact auxiliary loss polynomial checks before killing:',count);
// Test the tempting global monotonicity of H using the independent
// positive-integer expansion. The omitted input mass is <= 1/X.
const pwr=128, common=four(pwr), hh=Array(19).fill(0n);
for(let x=1;x<=X;x+=2){
  let y=x,A=0;
  for(let b=0;b<hh.length;b++){
    const k=ceilLog(y);
    assert(A+k<=pwr);
    hh[b]+=9n**BigInt(b)*four(pwr-A-k);
    let a;
    [y,a]=next(y); A+=a;
  }
}
const lowerBound=b=>hh[b]-common/(2n*3n**BigInt(b))-1n;
const upperBound=b=>hh[b]+common/BigInt(X);
for(const b of [14,16]){
  assert((lowerBound(b+1)-upperBound(b))*100000n>BigInt(b===14?19:59)*common);
  assert(upperBound(b+2)<lowerBound(b+1));
  console.log('certified rise at',b,'at least',Number(lowerBound(b+1)-upperBound(b))/Number(common),'then fall');
}
