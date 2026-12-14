'use strict';
// Exact discrete checks + a numerical integration check of the finite identity.
const assert=require('node:assert/strict');
const T=n=>n%2?(3*n+1)/2:n/2;
let prefixes=0, congruences=0, checked=0, integralCases=0, worst=0;
// Enumerate every composition of s<=15. Z is computed in reverse order.
for(let s=1;s<=15;s++)for(let mask=0;mask<2**(s-1);mask++){
  const a=[];
  let last=0;
  for(let i=1;i<=s;i++)if(i===s||((mask>>(i-1))&1)){
    a.push(i-last);last=i;
  }
  const n=a.length,M=3**(n+1),inv=(M+1)/2;
  let z=0,p=1,L=0,num=0;
  for(let i=n-1;i>=0;i--){
    for(let j=0;j<a[i];j++){p=(p*inv)%M;L++}
    z=(z+p*3**(n-1-i))%M;
    num+=2**(s-L)*3**(n-1-i);
  }
  assert.equal(L,s);assert.equal((2**s*z-num)%M+M,M);
  // Solve 3^n x + num = 2^s (mod 2^(s+1)) for the odd input.
  let x=0;
  for(let j=0;j<=s;j++)if((3**n*x+num-2**s)%2**(j+1)!==0)x+=2**j;
  assert.equal(x%2,1);
  const seen=new Set();
  for(let j=0;j<3;j++){
    const u=x+2**(s+1)*j;
    let y=u;
    for(const r of a){
      assert.equal(y%2,1);
      y=(3*y+1)/2**r;
      assert(Number.isSafeInteger(y)&&y%2===1);
    }
    assert.equal(y%M,(z+3**n*(u%3)*p)%M);
    assert.equal(y%(M/3),z%(M/3));seen.add(y%M);congruences++;
  }
  assert.equal(seen.size,3);prefixes++;
}
// Test real endpoints x=j/3. Between consecutive endpoints all summands
// in the defect identity are constant. Numeric integration uses their exact lengths.
for(const K of [2,5,10,37,100,300,1000])for(let seed=0;seed<4;seed++){
  const R=3072, limit=2*R+10;
  const g=new Int8Array(limit+1),F=new Int32Array(limit+1);
  const A=new Int32Array(limit+1),def=new Int32Array(limit+1);
  // Label by first entry to [1,K], independent of any conjectural long-range input.
  for(let i=1;i<=limit;i++){
    let y=i,count=0;
    while(y>K){y=T(y);assert(++count<5000&&Number.isSafeInteger(y))}
    g[i]=seed===0?1:seed===1?Number(y===1):((y*17+seed*7)%5<2?-1:1);
    F[i]=F[i-1]+g[i];A[i]=A[i-1]+(i%3===2?g[i]:0);
  }
  for(let i=1;i<=R;i++){
    if(i>K)assert.equal(g[i],g[T(i)]);
    def[i]=def[i-1]+g[i]-g[T(i)];
  }
  let lhs=0,base=0,ap=0,jump=0,exception=0;
  for(let j=1;j<3*R;j++){
    const x=Math.floor(j/3),a=Math.floor(j/6),b=Math.floor(j/2),c=Math.floor((j+1)/2);
    assert.equal(F[x],F[a]+A[c]+def[x]);checked++;
    const w=3/(j*(j+1));
    lhs+=(F[x]-F[a]-F[b]/3)*w;
  }
  // Integrate each original count F after the change of variables.
  for(let i=1;i<=3*R/2;i++){
    const w=(i,U)=>Math.max(0,1/i-1/U);
    base+=g[i]*(w(i,R)-0.5*w(i,R/2)-0.5*w(i,3*R/2));
    ap+=1.5*g[i]*(Number(i%3===2)-1/3)*w(i,3*R/2);
    if(i%3===2)jump+=g[i]*Math.max(0,3/(2*i-1)-Math.max(3/(2*i),1/R));
    if(i<=K)exception+=(g[i]-g[T(i)])*w(i,R);
  }
  worst=Math.max(worst,Math.abs(lhs-base),Math.abs(lhs-ap-jump-exception));
  assert(worst<1e-10);integralCases++;
}
console.log({prefixes,congruences,checked,integralCases,worst});
