"use strict";
// node check-phase-sums.cjs
const assert=require("node:assert/strict");
const mod=(a,m)=>(a%m+m)%m;
const two=n=>2n**BigInt(n),three=n=>3n**BigInt(n);
// 3^630929 < 2^1000000 < 3^630930
assert(three(630929)<two(1000000) && two(1000000)<three(630930));
const k=120001n;
// 16(log2 q - k/140 - 6)>k+4 at the left endpoint and after it.
assert(16n*(1400n*(k-2n)-143n*k-6n*143n*140n)>(k+4n)*143n*140n);
assert(16n*(1400n-143n)>143n*140n);
assert(20n**140n<two(Number(k-852n*140n)));
for(let K=500;K<=176000;K++){
  const d=K<=120000?8:160;
  const twiceLower=Math.min(120000,K-32);
  assert(3*(d*twiceLower-2*K-6*d)>2*d*(K+2));
}
// Allowed gaps satisfy |g theta - h|<2theta-1, theta<log_3 2.
// Relax the threshold to .261860 and bound possible h for small g.
let gaps=[];
for(let g=1;g<=6;g++)for(let h=0;h<=g;h++){
  if(g*630930-h*1000000<=-261860 || g*630928-h*1000000>=261860)continue;
  if(g===2 && h===1)continue; // equality with the actual strict threshold
  gaps.push([g,h]);
  assert(two(g)*(80n/three(h))<=64n);
}
assert.deepEqual(gaps,[[3,2],[5,3],[6,4]]);
for(let C=-64;C<=64;C+=8) for(const e of [-1,1])assert((C+e)%27!==0);
assert(8n*three(2)-9n*two(3)===0n);
assert(12n*three(3)-two(2)*three(2)-9n*two(5)===0n);
console.log({gaps,oppositeCarries:"verified"});

// Synthetic cyclic parity words; the associated states are rational.
function test(p,q,g,seed,width=24,cap=8) {
  const N=q*g,d=p*g;
  let h=1;
  while(mod(-p*h,q)!==1)h++;
  assert(h<q);
  const U=[],b=[],D=two(N)-three(d);
  for(let i=0;i<N;i++){
    const r=mod(-p*i,q);
    seed=(Math.imul(seed,1664525)+1013904223)>>>0;
    U.push(r+(r*100<=width*q && seed>>>31 ? q:0));
  }
  let a=0n;
  for(let i=0;i<N;i++){
    const v=(U[(i+1)%N]-U[i]+p)/q;
    assert(v===0 || v===1);
    b.push(v); a=(v ? 3n*a+two(i) : a);
  }
  const nums=[a];
  for(let i=0;i<N;i++){
    let t=b[i]?3n*nums[i]+D:nums[i];
    assert(t%2n===0n);nums.push(t/2n);
  }
  assert(nums[N]===nums[0]);
  const shifts=Array.from({length:8},(_,r)=>h*(q/2+r)%N);
  let base=shifts[0];
  const byPhase=Array.from({length:N-1},(_,i)=>i+1)
    .filter(i=>{let j=mod(q/2-p*i,q);return 100*j<=width*q || j>=q-7;})
    .sort((i,j)=>mod(q/2-p*i+7,q)-mod(q/2-p*j+7,q));
  const sums=Array.from({length:9},()=>[]);
  let pairs=0;
  for(let mask=0;mask<256;mask++){
    let s=0n,sz=0;
    for(let j=0;j<8;j++) if(mask>>j&1){s+=nums[shifts[j]];sz++;}
    if(sz>cap)continue;
    for(const [m0,s0] of sums[sz]){
      assert(s!==s0);
      let ok=false;
      for(const i of byPhase){
        let diff=0;
        for(let j=0;j<8;j++)diff+=((mask>>j&1)-(m0>>j&1))*(U[(shifts[j]+i)%N]-U[shifts[j]]);
        if(diff!==0){assert(Math.abs(diff)===q);ok=true;break;}
      }
      assert(ok);pairs++;
    }
    sums[sz].push([mask,s]);
  }
  console.log({p,q,g,N,base,width,cap,pairs});
}
for(const g of [1,2,3,5])test(665,1054,g,5031+g);
for(const g of [1,2,3,5])test(665,1054,g,631+g,36,3);
