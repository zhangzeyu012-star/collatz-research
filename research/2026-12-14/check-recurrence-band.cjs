"use strict";
// node check-recurrence-band.cjs
const assert = require("node:assert/strict");
function gcd(a,b) {
  while(b) [a,b]=[b,a%b];
  return a<0n ? -a:a;
}
const pow3 = Array.from({length:100},(_,i)=>3n**BigInt(i));
function rank(matrix) {
  let a=matrix.map(row=>row.slice()), k=0;
  if (!a.length) return 0;
  for(let j=0;j<a[0].length && k<a.length;++j) {
    let h=k;
    while(h<a.length && !a[h][j]) h++;
    if(h===a.length) continue;
    [a[h],a[k]]=[a[k],a[h]];
    for(let i=k+1;i<a.length;i++) if(a[i][j]) {
      const p=a[k][j],q=a[i][j];
      let g=0n;
      for(let t=j;t<a[i].length;t++) {
        a[i][t]=p*a[i][t]-q*a[k][t];
        g=gcd(g,a[i][t]);
      }
      if(g>1n) for(let t=j+1;t<a[i].length;t++) a[i][t]/=g;
    }
    k++;
  }
  return k;
}
// A rational kernel contains a vector nonzero at both endpoints iff
// deleting either endpoint column leaves the rank unchanged.
function recurrence(B,d) {
  let H=B.slice(d).map((_,i)=>B.slice(i,i+d+1)),r=rank(H);
  return r<=d && rank(H.map(row=>row.slice(1)))===r &&
    rank(H.map(row=>row.slice(0,-1)))===r;
}
function wordB(mask,n) {
  const a=[pow3[n]];
  for(let j=0;j<n;j++) a.push(a[j]/((mask>>j)&1?3n:1n));
  return a;
}
// Check actual existence of a compatible periodic extension by enumerating
// all periods up to 2^(d-1), testing the recurrence on every cyclic offset.
function canExtend(mask,n,d) {
  for(let l=1;l<=2**(d-1);l++) {
    const bits=mask%2**l;
    let ok=true;
    for(let j=l;j<n;j++) if(((mask>>j)^(mask>>(j%l)))&1) ok=false;
    if(!ok) continue;
    let a=[pow3[l+d]];
    for(let j=0;j<l+d-1;j++)
      a.push(a[j]/((bits>>(j%l))&1?3n:1n));
    if(recurrence(a,d)) return true;
  }
  return false;
}
for(let d=1;d<=5;d++) {
  const n=d*(d+1)/2;
  let count=0,near=0;
  for(let mask=0;mask<2**n;mask++) {
    let B=wordB(mask,n);
    if(recurrence(B,d)) {
      count++;
      // n>=period bound except d=5, where l=16 could need one extra bit.
      const ok=canExtend(mask,n,d) ||
        (d===5 && canExtend(mask+2**n,n+1,d));
      assert(ok,JSON.stringify({mask,d,n}));
    }
    if(d>=2 && d<=4 && mask<2**(n-1) && recurrence(B.slice(0,n),d)) {
      let ok=false;
      for(let b=0;b<2;b++)
        ok ||= recurrence(wordB(mask+b*2**(n-1),n),d);
      if(!ok) near++;
    }
  }
  console.log({d,n,words:2**n,count,nonextendibleAtJminus1:d>=2&&d<=4?near:null});
}
// Test the single-sequence implication on actual trajectories.
function path(x,n) {
  const X=[BigInt(x)], D=[0];
  for(let i=0;i<n;i++) {
    const y=X[i],b=y&1n;
    X.push((b?3n*y+1n:y)/2n);
    D.push(D[i]+Number(b));
    assert.equal(4n*X[i+1],2n*X[i]*pow3[Number(b)]+pow3[Number(b)]-1n);
  }
  return {X,D};
}
let real=0, low=0, identities=0;
for(let x=1;x<=2048;x++) {
  const {D,X}=path(x,32);
  const B=D.map(t=>pow3[32-t]);
  for(let d=1;d<=5;d++) {
    assert((1n<<32n)>BigInt(x)*12n**BigInt(d));
    real++;
    const passed=recurrence(B,d);
    assert.equal(passed,x<=2&&d>=2);
    if(passed) low++;
  }
  // Check (6) with two shifts having the same endpoint count and
  // at most two adjacent values at each intermediate position.
  for(let a=1;a<=8;a++) {
    const K=16;
    let u=D.slice(0,K+1),v=D.slice(a,a+K+1).map(t=>t-D[a]);
    if(u[K]!==v[K] || u.some((t,i)=>Math.abs(t-v[i])>1)) continue;
    const lhs=(1n<<16n)*(X[K]-X[a+K])-(X[0]-X[a])*pow3[u[K]];
    let rhs=0n;
    for(let i=1;i<K;i++) if(u[i]!==v[i])
      rhs-=BigInt(u[i]-v[i])*(1n<<BigInt(i-1))*pow3[u[K]-Math.min(u[i],v[i])-1];
    assert.equal(lhs,rhs);
    identities++;
  }
}
console.log({real,low,identities});
// Compare distances using the rational bounds for alpha from check-six-phase.cjs.
for(let a of [630929,630930]) {
  for(let s=1;s<=18;s++) {
    const b=(s*a)%1000000, dist=Math.min(b,1000000-b);
    if(s<=2) assert(dist>=2*a-1000000);
    if(s<=7) assert(dist>=2000000-3*a);
    assert(dist>=8*a-5000000);
  }
}
assert.equal(3**12-1,531440);
let phi=Array.from({length:100001},(_,i)=>i);
for(let k=2;k<phi.length;k++) if(phi[k]===k)
  for(let j=k;j<phi.length;j+=k) phi[j]-=phi[j]/k;
for(let k=1;k<phi.length;k++) assert(k<=2*phi[k]*phi[k]);
// A single B recurrence without the length condition can give a transient.
// x=2^20 has 20 even steps but is not on the 1,2 cycle at the start.
assert(recurrence(wordB(0,20),1));
assert.equal(path(2**20,20).X[20],1n);
console.log("checks passed");
