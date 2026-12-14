'use strict';
const assert = require('node:assert/strict');
// Exact conditional pair test: U_b,V_b have a common denominator 2*den.
let prev = [1n], den = 1n, past = null;
let fibres = 0, paired = 0;
for(let b=1;b<=7;b++){
  const d=prev.length, q=3*d, period=2*d;
  const factor=(1n<<BigInt(period))-1n;
  const D=Array(q).fill(0n);
  let y=1,h=0n;
  const odd=y=>y%3===2?3n*prev[((2*y-1)/3)%d]:0n;
  const half=y=>y%2?(y+q)/2:y/2;
  // Accumulate one complete period of the inverse of multiplication by 2.
  for(let j=0;j<period;j++){
    y=half(y);h+=odd(y)<<BigInt(j);
  }
  assert.equal(y,1);
  D[y]=h;
  for(let j=0;j<period;j++){
    y=half(y);
    const temp=h+factor*odd(y);
    assert.equal(temp%2n,0n);h=temp/2n;
    if(D[y]) assert.equal(h,D[y]);
    D[y]=h;
  }
  const U=D.map((_,y)=>D[2*y%q]);
  const V=D.map((_,y)=>factor*odd(y));
  den*=factor;
  const min=D.filter((_,i)=>i%3).reduce((a,b)=>a<b?a:b);
  let cross=0n, sq=0n;
  for(let j=0;j<q;j++){
    assert.equal(2n*D[j],U[j]+V[j]);cross+=U[j]*V[j];sq+=D[j]**2n;
  }
  const ps=prev.reduce((a,v)=>a+v*v,0n);
  assert.equal(3n*(sq-3n*factor*factor*ps),2n*cross);
  if(past){
    for(let j=0;j<d;j++){
      const sum=f=>f(j)+f(j+d)+f(j+2*d);
      const u=factor*past.U[j], v=factor*past.V[j];
      assert.equal(sum(i=>U[i]),3n*u);
      assert.equal(sum(i=>V[i]),3n*v);
      const uv=sum(i=>U[i]*V[i]);
      // Tails have one remaining trit, D1=(0,1,2), minimum on units 1.
      assert(uv>=u*v);
      fibres++;if(u*v>0n)paired++;
    }
  }
  assert(min>0n);
  past={U,V};prev=D;
}
console.log({fibres,paired});

// Reconstruct full inverse words from actual odd inputs vs compositions.
// For fixed cost l there are 2^(l-1) inputs mod 2^l. Odd-run stopping
// after exactly b letters requires the one extra terminal parity bit.
const maxL=18,targets=[2,3,4,6],hist=new Map();
let words=0, accepted=0, charges=0, repeated=0;
const buckets=targets.map(()=>new Map());
function add(key,v){hist.set(key,(hist.get(key)||0)+v)}
function key(y,a){
  const n=a.length;
  let start=0,block=3,ok=1;
  while(start+block+1<=n){
    const cost=a.slice(start,start+block).reduce((x,y)=>x+y,0);
    if(10*cost<19*block||10*cost>21*block)ok=0;
    start+=block;block=1;
  }
  return [n,y%3**n,a.reduce((x,y)=>x+y,0),ok].join('/');
}
for(let l=1;l<=maxL;l++){
  for(let x=1;x<2**(l+1);x+=2){
    let y=x,a=[],u=0;
    for(let i=0;i<l;i++){
      if(y%2){if(u)a.unshift(u);u=0;y=3*y+1;}
      y/=2;u++;
    }
    if(y%2===0)continue;
    a.unshift(u);add(key(y,a),1);
    if(key(y,a).endsWith('/1'))accepted++;
    words++;
  }
}
function build(a,l,m,c,peak){
  for(let k=1;l+k<=maxL;k++){
    const L=l+k,w=[...a,k],M=3*m,C=c*2**k+m;
    let y=0,r=C%M;
    for(let i=0;i<L;i++)r=(r%2?r+M:r)/2;
    y=r%2?r:r+M;
    const x=(2**L*y-C)/M;
    assert(Number.isSafeInteger(x)&&x>0&&x%2===1);
    let z=x;
    for(let i=w.length-1;i>=0;i--){
      z=(3*z+1)/2**w[i];
      assert(Number.isInteger(z)&&z%2===1);
    }
    assert.equal(z,y);
    add(key(y,w),-1);
    for(let i=0;i<targets.length;i++){
      const t=targets[i]/2;
      if(peak<=t&&M>t*2**L){
        assert(M<=1.5*t*2**L);
        const b=buckets[i],id=w.length+'/'+r;
        if(b.has(id))repeated++;
        b.set(id,(b.get(id)||0)+1);charges++;
      }
    }
    build(w,L,M,C,Math.max(peak,M/2**L));
  }
}
build([],0,1,0,1);
assert([...hist.values()].every(x=>x===0));
assert.equal(words,2**maxL-1);
console.log({words,accepted,charges,repeated});
// Numeric slack for inequalities in the analytic proof, not an asymptotic test.
const {log,exp}=Math;
assert(2*exp(.02)/(2-exp(.02))**2<2.2);
assert(1.9*log(2)-log(3)>.2 && 2.1*log(2)-log(3)<.36);
assert(.103*log(3)<.2&&.2-.103*log(1.5)>.15);
assert(.05/(.2-.05*log(2))<.4);
assert((1.1*13+1)*.002<.049);
assert(.00156*.002>3e-6 && .00156*.049*.079>4e-6);
assert(.99*3e-6/2>1.3e-6 && 1.3e-6>2*5e-7 && 5e-7>2*1e-7);
// A first large odd state may have an earlier even state >=Y.
let firstHits=0,wideNeeded=0;
for(const Y of [1024,4096,16384,65536]){
  const l=Math.log2(Y), large=new Set(),narrow=new Set();
  const T=x=>x%2?(3*x+1)/2:x/2;
  for(let x=1;x<2*Y;x++){
    let y=x;
    for(let j=0;j<l;j++)y=T(y);
    if(y%2&&y>=Y&&y<2*Y){large.add(y);if(x<Y)narrow.add(y);}
  }
  for(let x=1;x<Y;x++){
    let y=x;
    for(let j=0;j<500;j++){
      if(y%2&&y>=Y){
        if(j>=l){assert(large.has(y));firstHits++;if(!narrow.has(y))wideNeeded++;}
        break;
      }
      if(y===1)break;
      y=T(y);
    }
  }
}
console.log({firstHits,wideNeeded});
