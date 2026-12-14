'use strict';
// Run with node check-joint-offset.cjs. Small exact word checks and an
// independent finite-cost test of the signed residual identity, including shifts.
const assert = require('node:assert/strict');
function oddStep(x) {
  let y=3*x+1, a=0;
  while (y%2===0) {y/=2; a++;}
  return [y,a];
}
const mod=(x,m)=>((x%m)+m)%m;
function inverse2power(s,m) {
  let v=1;
  for (let i=0;i<s;i++) v=(v+(v%2)*m)/2;
  return v%m;
}
function offset(a,m) {
  let s=0,z=0,r=1;
  for (let i=a.length-1;i>=0;i--) {
    s+=a[i]; z=mod(z+r*inverse2power(s,m),m); r=mod(3*r,m);
  }
  return z;
}
let words=0,splits=0,progressions=0,edgeChecks=0;
const H=14, depth=6, C=Array.from({length:depth+1},()=>new Map());
C[0].set(0,[1]);
function visit(a,s) {
  let b=a.length,M=3**b;
  if (b>0) {
    words++;
    const f=offset(a,M);
    let num=0,q=0;
    for (const v of a) {num=3*num+2**q; q+=v;}
    assert.equal(mod(f*2**s-num,M),0);
    const key=s*M+f;
    C[b].set(key,(C[b].get(key)||0)+M);
    for (let n=1;n<=b;n++) {
      const old=a.slice(0,b-n), now=a.slice(b-n);
      const t=now.reduce((x,y)=>x+y,0);
      const z=offset(old,3**old.length);
      assert.equal(mod(offset(now,M)+3**n*inverse2power(t,M)*z,M),f);
      splits++;
    }
    if(s<=10 && b<=4) {
      const m=9, jump=m*2**(s+1);
      // Generate each CRT class by inverting an odd endpoint once.
      for(let z=0;z<m;z++) {
        const r=mod(offset(a,M*m)+M*inverse2power(s,M*m)*z,M*m);
        const y=r+(r%2?0:M*m)+2*M*m;
        const x0=(y*2**s-num)/M;
        assert(Number.isSafeInteger(x0));
        assert.equal(x0%m,z);
        for (let i=0;i<3;i++) {
          let x=x0+i*jump;
          for (const v of a) {
            const [next,w]=oddStep(x);
            assert.equal(w,v); x=next;
          }
          assert.equal(x,y+2*i*M*m);
        }
        progressions++;
      }
    }
  }
  if (b<depth) for (let v=1;v<=H-s;v++) visit(a.concat(v),s+v);
}
visit([],0);
function c(j,z,s) {
  if(j===0) return +(s===0);
  return (C[j].get(s*3**j+z%3**j)||0)/2**s;
}
function e(j,z,s) {
  let ans=c(j,z,s);
  if (j) for(let v=1;v<=s;v++) ans-=c(j-1,z,s-v)/2**v;
  return ans;
}
function p(j,s) {
  if(!j) return +(s===0);
  if(s<j) return 0;
  let cnt=1;
  for(let i=1;i<j;i++) cnt=cnt*(s-i)/i;
  return cnt/2**s;
}
function coeff(f,j,z,t,s) {
  let v=0;
  for(let h=j;h<=s;h++) v+=f(j,z,h)*p(t-j,s-h);
  return v;
}
function k(z) {
  let n=1; while(z>=3**(n+1)) n++; return n;
}
// At fixed total cost s, compute (P R_{b-1} - R_b) directly from the
// ternary tables and independently from its two sums over edges.
let maxError=0;
for (const u of [1,3,5,7,9,11,13,25,27,29,79,81,83,241,243,245,729,2189]) {
  for(let b=1;b<=depth;b++) for(let s=b;s<=H;s++) {
    for (const deleted of [false,true]) {
      const test=r=>Math.cos(1.7*r)+0.2;
      const r=s*Math.log(2)-b*Math.log(3);
      let lhs=-coeff(c,Math.min(k(u),b),u,b,s)*test(r),rhs=0;
      for(let a=1;a<=s-b+1;a++) {
        const z=(2**a*u-1)/3;
        if(!Number.isInteger(z)) continue;
        assert.deepEqual(oddStep(z),[u,a]);
        assert(k(z)>=k(u)-1);
        const w=deleted && z<=11?0:u/z;
        const real=w*test(r+Math.log(z/u)-a*Math.log(2)+Math.log(3));
        const model=3/2**a*test(r);
        const l=Math.min(k(z),b-1);
        lhs+=real*coeff(c,l,z,b-1,s-a);
        for(let j=0;j<=l;j++) {
          const value=coeff(e,j,z,b-1,s-a);
          if(j>=k(u)) rhs+=model*value;
          rhs+=(real-model)*value;
        }
      }
      maxError=Math.max(maxError,Math.abs(lhs-rhs));
      assert(Math.abs(lhs-rhs)<1e-11);
      edgeChecks++;
    }
  }
}
console.log({words,splits,progressions,edgeChecks,maxError});
