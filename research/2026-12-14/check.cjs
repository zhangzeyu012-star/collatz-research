// Run with node check.cjs. No packages, floating point logs or lookup files.
'use strict';
const assert = require('node:assert/strict');
const p = 301994n, q = 190537n, a = 16785921n, b = 10590737n;
const T = 1n << p, U = 3n ** q;
assert(T > U && (1n << a) < 3n ** b && p*b - a*q === 1n);
const bound = Number(q*T/(3n*(T-U)));
assert(bound < 2**40 && bound === 984572842736);
console.log('r <', Number(q+b), '=> candidate x <=', bound);
const test = process.argv.includes('--test');
const limit = test ? 2**21 : bound;
const crossings = test ? new Map() : null;

// A live class has x=u+m*t, y=v+2*h*t, h=3^i and m=2^(A_i+1).
// Only prefixes with m<=2*h remain live. Each child has t=e mod 2^cost.
let classes=0, singles=0, longest=0, witness=0, lastCross=0;
function check(x,y,i,h,m) {
  if (test) {
    for (let z=x,Y=BigInt(y);z<=limit;z+=Number(m),Y+=2n*BigInt(h)) {
      assert(!crossings.has(z));
      crossings.set(z,[i,Y]);
      if (typeof m==='bigint') break; // finish handles one point at a time
    }
  }
  if (i>lastCross) lastCross=i;
  if (y>=x && !(x===1 && i===1 && y===1))
    throw new Error('non-descent '+[x,y,i,h,m].join(' '));
}
function finish(x,y,i,h,m) {
  ++singles;
  for (;;) {
    if (i>longest) {longest=i; witness=x;}
    const n=3n*y+1n;
    if ((n&7n)===0n) return; // next cost is >=3
    const c=(n&3n)===0n ? 4n : 2n;
    y=n/c; m*=c; h*=3n; ++i;
    if (m>2n*h) {check(x,y,i,h,m); return;}
  }
}
function visit(u,v,i,h,m) {
  ++classes;
  if (i>longest) {longest=i; witness=u;}
  // While i<=29 we have v<2*h and half+H*e <8*3^30 <2^51.
  // m<=2^40 on entry, all integer operations here are exact.
  const half=(3*v+1)/2, H=3*h;
  for (let c=2;c<=4;c*=2) {
    // H is odd so H is its own inverse modulo 2 and 4.
    const e=((c/2-(half&3))*(H&3))&(c-1);
    const x=u+m*e;
    if (x>limit) continue;
    const y=(half+H*e)/(c/2), M=m*c;
    if (M>2*H) {
      // y-x strictly decreases with the remaining free parameter.
      check(x,y,i+1,H,M);
    } else if (i+1===30 || x+M>limit) {
      for (let z=x,t=0;z<=limit;z+=M,++t)
        finish(z,BigInt(y)+2n*BigInt(H)*BigInt(t),i+1,BigInt(H),BigInt(M));
    } else {
      visit(x,y,i+1,H,M);
    }
  }
}
visit(1,1,0,1,2);
console.log({classes,singles,longest,witness,lastCross});
if (test) {
  // Independently calculate each first crossing and its endpoint.
  for (let x=1;x<=limit;x+=2) {
    let y=BigInt(x), top=1n, bot=1n, result;
    for (let i=1;;++i) {
      let n=3n*y+1n, cost=0;
      while (n%2n===0n) {n/=2n; ++cost;}
      if (cost>2) break;
      y=n; top*=3n; bot*=2n**BigInt(cost);
      if (top<bot) {result=[i,y]; break;}
    }
    assert.deepEqual(crossings.get(x),result);
  }
  console.log('Direct comparison passed for',limit/2,'odd inputs.');
}
console.log('PASS: no binary first crossing with y>=x and x>1 in range.');
