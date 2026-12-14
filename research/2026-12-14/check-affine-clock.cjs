// Node check-affine-clock.cjs
// Exhaustive finite arithmetic checks, not tests of the asymptotic theorems.
'use strict';
const assert = require('node:assert/strict');
const mod = (a,b) => (a%b+b)%b;
const odd = a=>a%2;
const T = a => odd(a) ? (3*a+1)/2 : a/2;
function backwards(word,n,s){
  // Z_s mod 3^s by adding terms from the most recent odd bit first
  const pow=3**s, inv2=(pow+1)/2;
  let f=1,z=0,scale=1;
  for(let i=n-1;i>=0 && scale<pow;i--){
    f=(f*inv2)%pow;
    if(word>>i & 1){z=(z+scale*f)%pow;scale*=3;}
  }
  assert.equal(scale,pow);
  return z;
}
function exhaust(n,a,b,c,d,h=0){
  const M=2**n, seenA=new Uint8Array(M), seenB=new Uint8Array(M);
  let pSum=0,qSum=0,cov=0,hit=0,joined=0,steps=0,recovered=0;
  for(let x=0;x<M;x++){
    let A=a*3**h*x+c,B=b*x+d,P=0,Q=0,U=0,V=0,zero=false,merged=false;
    let RA=0,RB=0;
    for(let j=0;j<=n;j++){
      let s=h+P-Q,pos=s>=0;
      let [X,Y,r,t,w]=pos?[A,B,b,a,U]:[B,A,a,b,V];
      let pow=3**Math.abs(s), C=r*X-t*pow*Y;
      assert.ok(Number.isSafeInteger(t*pow*Y));
      let exact=(3**P*(b*c-a*3**h*d)/2**j+b*RA-a*3**s*RB);
      if(pos)assert.ok(C===exact); // negative s can insert rational denominator
      else assert.ok(C===3**(Q-h)*(a*3**h*d-b*c)/2**j+a*RB-b*pow*RA || Q<h);
      if((pos?P:Q)>=Math.abs(s)){
        const z=backwards(w,j,Math.abs(s));
        assert.equal(mod(C,pow),r*z%pow);
        if(s!==0) recovered++;
        // Enumerate compatible trit lifts, including when t is divisible by 3.
        const u=Math.floor(mod(X,t*pow)/pow);
        assert.ok(u>=0&&u<t);
        const cs=r*(u*pow+z)%(t*pow);
        assert.ok(Number.isInteger((cs-C)/(t*pow)));
        assert.equal((r*X-cs)/(t*pow)+(cs-C)/(t*pow),Y);
        if(pow>1){
          const prev=r*mod(u*pow+z,t*pow/3)%(t*pow/3);
          assert.ok([0,1,2].includes((cs-prev)/(t*pow/3)));
        }
      }
      if(s===0) zero=true;
      if(merged) assert.ok(s===0&&C===0);
      if(!s&&!C&&a===b) merged=true;
      if(j===n)break;
      const e=odd(A),f=odd(B);
      // Flipping free bit j toggles both input bits, so their product is predictable.
      assert.equal(odd(A+a*3**(h+P)),1-e);
      assert.equal(odd(B+b*3**Q),1-f);
      if(!merged)steps+=e^f;
      U+=e*2**j; V+=f*2**j; P+=e; Q+=f;
      RA=(e?3*RA+1:RA)/2; RB=(f?3*RB+1:RB)/2;
      A=T(A); B=T(B);
    }
    assert.equal(seenA[U]++,0);
    assert.equal(seenB[V]++,0);
    assert.ok(!merged||zero);
    pSum+=P;qSum+=Q;cov+=(2*P-n)*(2*Q-n);
    hit+=+zero;joined+=+merged;
  }
  assert.equal(pSum,M*n/2);assert.equal(qSum,M*n/2);
  console.log({n,a,b,c,d,h,M,hit,joined,jumpMean:steps/M,normalizedCov:cov/(M*n),recovered});
}
exhaust(15,5,1,0,0);
exhaust(13,9,5,7,3);
exhaust(13,1,1,1,0);
exhaust(13,1,1,0,0,2);

// For the half-rotation example, verify uniformity in every circular half-window.
const n=12, H=2**(n/2), M=H**2;
for(let i=0;i<n;i++){
  const seen=new Uint8Array(M);
  for(let x=0;x<M;x++){
    const a=((x<<n|x)>>i)%M, b=(a%H)*H+Math.floor(a/H);
    assert.equal(seen[(a%H)*H+(b%H)]++,0);
    assert.equal(a.toString(2).split('1').length,b.toString(2).split('1').length);
  }
}
console.log('OK: affine identities, trit lifts, Haar prefixes, circular example.');

