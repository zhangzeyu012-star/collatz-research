'use strict';
const assert=require('node:assert/strict');
// H_2(1/44) > 2*391/5000 and
// (lambda-1)*391/5000-lambda/44 > 97/10000, lambda = log_2 3.
assert((44n**44n)**5000n > (43n**43n)**5000n * 2n**(782n*44n));
assert(3n**(782n*44n-10000n)>2n**((782n+97n)*44n));
const mod=(v,m)=>(v%m+m)%m;
const pow2=n=>1n<<BigInt(n);
function pow(a,n,m){
  let w=1n;
  while(n>0n){
    if(n&1n)w=w*a%m;
    a=a*a%m;n>>=1n;
  }
  return w;
}
function inv(a,d){
  let x=1n;
  for(let j=1;j<d;j*=2)x=mod(x*(2n-a*x),pow2(d));
  assert.equal(mod(x*a,pow2(d)),1n);
  return x;
}
function next(x){return (x%2n?3n*x+1n:x)/2n;}
// The random interval may equivalently start at a uniform residue for
// grid points. Count intersections exactly over all odd multipliers.
let pairs=0;
for(let d=2;d<=9;d++){
  const M=2**d;
  for(let r=1;r<=d;r++){
    const w=M>>r;
    for(let diff=1;diff<M;diff++){
      let both=0;
      for(let a=1;a<M;a+=2){
        const s=(diff*a)%M;
        both+=Math.max(0,w-s)+Math.max(0,w-(M-s));
      }
      assert(2*both<=w*w);
      pairs++;
    }
  }
}
function getB(m,d){
  return (pow(81n,pow2(m-1),pow2(m+3+d))-1n)/pow2(m+3);
}
function baseline(l){
  let t=0n;
  for(let j=0;j<l-1;j++){
    const M=pow2(j+5);
    if((9n*pow(81n,t,M)+7n)%M!==0n)t+=pow2(j);
  }
  const M=pow2(l+3);
  assert.equal((9n*pow(81n,t,M)+7n)%M,0n);
  return t;
}
// Form suffix residues directly from the locations of the even steps.
function support(d,q){
  const out=[],M=pow2(d);
  function walk(i,h,a){
    if(h===q){out.push(a);return;}
    for(let j=i;j<=d-1-(q-h);j++)
      walk(j+1,h+1,mod(a-pow2(j)*inv(3n**BigInt(j-h),d),M));
  }
  walk(0,0,0n);
  assert.equal(new Set(out).size,out.length);
  return out;
}
const cache=new Map();
let suffixTests=0,fullTests=0;
function test(l,d,q,verifyAll){
  const m=l-d,M=pow2(d),R=pow2(l-1);
  assert(m>=d&&d>=3);
  const B=getB(d,d);
  assert.equal(getB(m,d),B);
  const A=inv(-7n*B*pow(3n,BigInt(m),M),d),t0=baseline(l);
  const key=d+'_'+q;
  if(!cache.has(key))cache.set(key,support(d,q));
  let t=R,chosen,largestGap=0;
  const set=[];
  for(const a of cache.get(key)){
    const u=a*A%M,w=(t0+pow2(m-1)*u)%R;
    if(w<t){t=w;chosen=a;}
    set.push(Number(u));
    if(verifyAll)check(w,a);
  }
  set.sort((x,y)=>x-y);
  for(let j=0;j<set.length;j++)
    largestGap=Math.max(largestGap,(j+1===set.length?set[0]+Number(M):set[j+1])-set[j]);
  assert(t* M<=R*BigInt(largestGap));
  check(t,chosen);
  function check(w,a){
    const k=4n*w+1n,P=pow2(l+3);
    let z=(pow(3n,k+1n,P)-1n)/8n;
    assert.equal(z%2n,1n);
    let zeros=0;
    for(let j=0;j<l;j++){
      if(j===m)assert.equal((z+1n)%M,a);
      if(j<m||j===l-1)assert.equal(z%2n,1n);
      if(!(z%2n))zeros++;
      z=next(z);
    }
    assert.equal(zeros,q);suffixTests++;
    if(k<=2400n){
      const x=pow2(k)-1n;
      let y=x;
      for(let i=0;i<Number(k)+3;i++)y=next(y);
      assert.equal(y,(3n**(k+1n)-1n)/8n);
      const start=y;
      for(let i=0;i<l-1;i++)y=next(y);
      assert.equal(y%2n,1n);
      assert(y*pow2(l-1)>=start*3n**BigInt(l-1-q));fullTests++;
    }
  }
  return {l,d,q,count:set.length,relativeGap:largestGap/Number(M),
    kBits:(4n*t+1n).toString(2).length};
}
for(let d=3;d<=9;d++)for(let l=2*d;l<=2*d+12;l++)
  for(let q=0;q<=Math.min(3,d-1);q++)test(l,d,q,true);
for(const l of [64,81,121,256,513])console.log(test(l,28,3,false));
console.log({pairs,suffixTests,fullTests});
