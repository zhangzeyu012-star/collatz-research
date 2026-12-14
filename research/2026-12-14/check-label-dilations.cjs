'use strict';
// Exact finite checks for the shortcut-map disintegration. No presumed basin data.
const assert = require('node:assert/strict');
const mod = (x,m) => ((x % m) + m) % m;
const step = x => x%2 ? (3*x+1)/2 : x/2;
function binomial(n,b) {
  let z=1;
  for(let i=1;i<=b;i++) z=z*(n+1-i)/i;
  return z;
}
let words=0, oddBlocks=0, residueChecks=0, endpoints=0, affinePairs=0;
const previous=new Map(), powers=new Map();
for(let n=0;n<=13;n++) {
  const grouped=new Map(), first=new Map();
  for(let x=1;x<=2**n;x++) {
    let y=x,b=0,c=0,bits=[];
    for(let j=0;j<n;j++) {
      const a=y%2; bits.push(a);
      if(a){ c=3*c+2**j; b++ }
      y=step(y);
    }
    const m=3**b, r=y%m;
    assert.equal(2**n*y,m*x+c);
    const key=b+':'+r;
    grouped.set(key,1+(grouped.get(key)||0));
    if(b===0 || bits[0]===0) { words++; continue }
    // Read the positive costs from the right, independently recovering the endpoint class.
    let s=0,z=0,pow=1,inv=1;
    for(let i=n-1;i>=0;i--){
      s++; inv=(inv*((m+1)/2))%m;
      if(bits[i]){z=(z+pow*inv)%m;pow*=3}
    }
    assert.equal(pow,m);assert.equal(s,n);assert.equal(z,r);
    first.set(key,1+(first.get(key)||0));oddBlocks++;words++;
  }
  for(let b=0;b<=n;b++) {
    let total=0;
    for(const [key,v] of grouped) if(key.startsWith(b+':')){
      total+=v;
      if(b>0)assert.equal(v,(first.get(key)||0)+(previous.get(key)||0));
      residueChecks++;
    }
    assert.equal(total,binomial(n,b));
    powers.set(n+','+b,[n,b]);
  }
  previous.clear();for(const [k,v] of grouped) previous.set(k,v);
}
// Compare the inverse arithmetic progressions with direct counting on [1,N].
for(const N of [33,1087,3001]) for(let n=1;n<=10;n++){
  const direct=new Map(), inverse=new Map();
  const put=(m,x,b,y)=>{
    const key=b+':'+y;
    if(!m.has(key))m.set(key,[]);
    m.get(key).push(x);
  };
  for(let x=1;x<=N;x++){
    let y=x,b=0;
    for(let i=0;i<n;i++){b+=y%2;y=step(y)}
    put(direct,x,b,y);
  }
  for(let a=0;a<2**n;a++){
    let c=0,b=0;
    for(let j=0;j<n;j++)if((a>>j)&1){c=3*c+2**j;b++}
    let m=3**b,inv=1;
    for(let j=0;j<n;j++)inv=(inv*((m+1)/2))%m;
    let r=(c*inv)%m;
    const lo=Math.ceil((m+c)/2**n),hi=Math.floor((N*m+c)/2**n);
    for(let y=lo+mod(r-lo,m);y<=hi;y+=m){
      const x=(2**n*y-c)/m;
      assert(Number.isInteger(x)&&x>=1&&x<=N);
      put(inverse,x,b,y);endpoints++;
    }
  }
  for(const a of inverse.values())a.sort((x,y)=>x-y);
  assert.deepEqual(inverse,direct);
}
// The slope ratio determines at most one partner group. Also test the leading
// coefficient elimination used for two affine pairs of distinct ratios.
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
for(const [n,b] of powers.values()){
  const ratios=new Set();
  let last=null;
  for(const [t,h] of powers.values()){
    const A=2n**BigInt(n)*3n**BigInt(h),B=2n**BigInt(t)*3n**BigInt(b);
    const divisor=gcd(A,B),ratio=(A/divisor)+'/'+(B/divisor);
    assert(!ratios.has(ratio));ratios.add(ratio);
    for(let j=1n;j<=4n;j++) {
      assert.equal(A**j===B**j,t===n&&b===h);
      if(last) assert.notEqual((A*last[1])**j,(B*last[0])**j);
      affinePairs++;
    }
    last=[A,B];
  }
}
console.log({words,oddBlocks,residueChecks,endpoints,affinePairs});
