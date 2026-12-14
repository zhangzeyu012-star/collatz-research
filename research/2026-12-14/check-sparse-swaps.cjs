'use strict';
const assert=require('node:assert/strict');
const T=x=>(x&1n)?(3n*x+1n)>>1n:x>>1n;
const mod=(a,b)=>((a%b)+b)%b;
function v2(x){
  assert(x>0n);
  return (x&-x).toString(2).length-1;
}
function inverse(x,m){
  let u=m,v=mod(x,m),c=0n,d=1n;
  while(v){
    const q=u/v;[u,v]=[v,u-q*v];[c,d]=[d,c-q*d];
  }
  assert.equal(u,1n);return mod(c,m);
}
function oddFactorial(k){
  let a=1n;for(let j=2n;j<=BigInt(k);j++)a*=j;
  return a>>BigInt(v2(a));
}
function jump(x,bits,k){
  const P=oddFactorial(k),M=1n<<BigInt(bits.length);
  // Lift one binary digit at a time, tracking the slope numerator.
  let a=0n,z=0n,p=1n,i=1n;
  for(const d of bits){
    if(Number(z%2n)!==d){a+=i;z+=p}
    assert.equal(Number(z%2n),d);
    z=T(z);if(d)p*=3n;i*=2n;
  }
  const r=mod(a-x,M);
  const j=r+M*mod(-r*inverse(M,P),P);
  return j||M*P;
}
function seed(m){
  const n=BigInt(m*m),p=3n**n*11n,q=10n<<n;
  const k=BigInt(Math.floor(Math.sqrt(m)));
  let u=(p+q-1n)/q;
  u+=mod((1n<<k)-u,2n<<k);
  return u;
}
const seen=new Set();
let swaps=0,congruences=0,checked=0;
function verify(x,J,k){
  assert(x%2n===1n&&J>0n&&J%6n===0n);
  assert(!seen.has(x)&&!seen.has(x+J));
  seen.add(x);seen.add(x+J);
  const original=T(x),other=T(x+J);
  assert.equal(other-original,3n*J/2n);
  assert.equal(original%3n,2n);assert.equal(other%3n,2n);
  for(let q=1n;q<=BigInt(k);q++){assert.equal((other-original)%q,0n);congruences++}
  swaps++;
}
for(let i=1;i<=3;i++){
  const skip=2**i;
  let m=2**(2*i+5)+2**(i-1),u=seed(m),steps=0;
  for(let j=0;j<5;j++){
    const n=m*m,L=(m+skip)**2-n,k=Math.floor(Math.sqrt(m)),kp=Math.floor(Math.sqrt(m+skip));
    assert.equal(v2(BigInt(m)),i-1);assert.equal(v2(u),k);
    const bits=Array(L+kp+1).fill(1);
    bits[L+kp]=0;
    const J=jump(u-1n,bits,k);
    assert.equal(v2(u+J),L+kp);assert.equal(v2(J),k);
    assert(J.toString(2).length<=Math.floor(m**1.5));
    verify(u-1n,J,k);
    const p=3n**BigInt(n),den=1n<<BigInt(n);
    assert(10n*u*den>=11n*p&&100n*(u+J)*den<=111n*p);
    const next=(3n**BigInt(L)*(u+J))>>BigInt(L);
    let actual=T(u-1n+J);
    // Only the first transition is exchanged.
    for(let r=1;r<L;r++){
      if(r===33&&L>1000){
        const skip=L-66;
        const scaled=actual+1n;
        assert.equal(scaled&((1n<<BigInt(skip))-1n),0n);
        actual=(scaled>>BigInt(skip))*3n**BigInt(skip)-1n;
        r+=skip;
      }
      assert.equal(actual&1n,1n);actual=T(actual);checked++;
    }
    assert.equal(actual+1n,next);
    m+=skip;u=next;steps+=L;
  }
  console.log({ray:i,steps,finalBits:u.toString(2).length});
}
// Blocks 110 and 101. Concatenating all binary words by length supplies
// every finite block pattern. Verify the scheduled jump then the forced word.
const chunks=[];
for(let n=1;chunks.length<12000;n++)for(let z=0;z<2**n;z++)
  for(const c of z.toString(2).padStart(n,'0'))chunks.push(...(c==='0'?[1,1,0]:[1,0,1]));
let m=257,offset=0;
const m0=BigInt(m*m),p0=9n**m0,d0=8n**m0;
let x=p0/d0+1n; // arbitrary phase in (1,1.001), then lift first k bits
let k0=Math.floor(Math.sqrt(m));
x+=jump(x,chunks.slice(0,k0),k0);
let patternBits=0;
for(let j=0;j<3;j++){
  const L=(m+2)**2-m*m,k=Math.floor(Math.sqrt(m)),kp=Math.floor(Math.sqrt(m+2));
  const bits=chunks.slice(offset,offset+3*L+kp);assert.equal(bits.length,3*L+kp);
  const J=jump(x,bits,k);
  verify(x,J,k);assert(v2(J)>=k);
  let y=x+J;
  for(let r=0;r<3*L;r++){
    assert.equal(Number(y%2n),bits[r]);y=T(y);patternBits++;
  }
  let a=y;
  for(let r=0;r<kp;r++){assert.equal(Number(a%2n),bits[3*L+r]);a=T(a)}
  x=y;offset+=3*L;m+=2;
}
console.log({swaps,congruences,checked,patternBits});

// Finite audit of branch charging in the sparse deletion argument.
// Small blocks exercise the algebra, not the asymptotic lower bound.
function power2(i){return 1n<<BigInt(i)}
function divideCost(x){
  const v=3n*x+1n,a=v2(v);return [a,v>>BigInt(a)];
}
let visits=0,blocked=0,leaves=0,leafWeight=0n,blockedWeight=0n;
const budget=23,forbidden=new Set([82n,85n,113n,181n,227n,301n,341n,365n,401n,455n]);
for(const z of [17n,19n,23n,25n,29n,31n,35n,37n,41n]){
  const prefixes=new Map();
  function grow(w,i,L,c,word,bad){
    const slope=3n**BigInt(i);
    assert.equal(w*slope+c,z*power2(L));
    const id=i+':'+w;
    assert(!prefixes.has(id));prefixes.set(id,word);
    if(i===7){
      let x=w,check=false;
      for(const a of [...word].reverse()){
        const [r,y]=divideCost(x);
        assert.equal(r,a);
        for(let j=0;j<r;j++){check ||=forbidden.has(x);x=T(x)}
        assert.equal(x,y);
      }
      assert.equal(x,z);assert.equal(check,bad);
      const weight=slope*power2(budget-L);
      assert(w*weight<=z*power2(budget));
      leaves++;leafWeight+=weight;
      if(bad){blocked++;blockedWeight+=weight}
      return;
    }
    for(let a=1;L+a+(6-i)<=budget;a++){
      const t=w*power2(a)-1n;
      if(t%3n)continue;
      const u=t/3n;
      if(u<=z)continue;
      const [r,v]=divideCost(u);
      assert.equal(r,a);assert.equal(v,w);
      let loss=bad||forbidden.has(u);
      for(let j=1;j<a;j++){
        const even=w*power2(j);
        assert.equal((even*power2(a-j)-1n)/3n,u);
        loss ||=forbidden.has(even);
      }
      visits++;
      grow(u,i+1,L+a,c*power2(a)+slope,[...word,a],loss);
    }
  }
  grow(z,0,0,0n,[],false);
}
assert(0n<blockedWeight&&blockedWeight<leafWeight);
console.log({visits,leaves,blocked,leafWeight,blockedWeight});
