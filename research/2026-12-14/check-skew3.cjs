// node check-skew3.cjs
// Finite exact checks on actual trajectories. All valuation bounds are scaled by 3.
'use strict';
const assert = require('node:assert/strict');
const chi = m => [0n,1n,-1n][(m%3+3)%3];
const v2 = x => (x&-x).toString(2).length-1;
function v3(x) {
  assert(x!==0n);
  let n=0;
  while(x%3n===0n){n++;x/=3n;}
  return n;
}
// Fraction-free elimination with full pivoting by availability (not magnitude).
// The absolute value of the last pivot is a nonzero rank-order minor.
function minor(A) {
  const n=A.length;
  let last=1n;
  for(let k=0;k<n;k++){
    let r=k,c=k;
    while(r<n){
      for(c=k;c<n && A[r][c]===0n;c++){}
      if(c<n)break;
      r++;
    }
    if(r===n)return [k,last];
    if(r!==k)[A[k],A[r]]=[A[r],A[k]];
    if(c!==k)for(const row of A)[row[c],row[k]]=[row[k],row[c]];
    for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){
      const t=A[k][k]*A[i][j]-A[i][k]*A[k][j];
      assert.equal(t%last,0n);
      A[i][j]=t/last;
    }
    last=A[k][k];
  }
  return [n,last];
}
function trajectory(h,m,terminal){
  // Lift one bit for each cost-1 step, two bits for each cost-2 step.
  let z=BigInt(terminal),mod=8n;
  for(let i=m-1;i>=0;i--)for(let j=h(i);j>=0;j--){
    const p=j===h(i)?4n:2n;
    mod*=p;
    const inv=(mod%3n===1n?2n*mod+1n:mod+1n)/3n;
    z=((p*z-1n)*inv)&(mod-1n);
  }
  const Y=[-2n*z-1n];
  for(let i=0;i<m;i++){
    for(let j=0;j<=h(i);j++){
      const num=3n*z+1n;
      const b=j===h(i)?2:1;
      assert.equal(v2(num),b);
      z=num>>BigInt(b);
    }
    Y.push(-2n*z-1n);
    assert.equal((Y[i]-1n)*3n**BigInt(h(i)+1),Y[i+1]<<BigInt(h(i)+2));
  }
  assert.equal(z%8n,BigInt(terminal));
  return Y;
}
function low2(s,a,C){
  let l=0;
  for(let i=0;i<s;i++){
    const k=Math.floor(i/2);
    l+=a*k+C*(2*(s-1-i)*k+k*(k-1)/2);
  }
  return l;
}
function low3(s,b,C){
  let l=0;
  const K=Math.floor(s/3);
  for(let i=0;i<s;i++){
    const f=k=>b*k+C*(2*(s-1-i)*k-k*(k+1)/2);
    l+=Math.min(f(Math.min(Math.floor(i/2)+1,K)),f(K));
  }
  return l;
}
function test(H,C,N,end){
  const h=i=>H[i%3]+C*Math.floor(i/3);
  const a=Math.min(...H.map((v,i)=>3*(v+2)-C*i));
  const b=Math.min(0,...H.map((v,i)=>3*(v+1)-C*i));
  assert(a>=0);
  const m=4*N;
  const Y=trajectory(h,m,end);
  const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>chi(i-j)*Y[i+j]));
  const [s,d]=minor(A);
  assert(s>=3 && s%2===0);
  const L=low2(s,a,C),R=low3(s,b,C);
  // Columnwise tail errors are allowed provided replacing j columns
  // never lowers the predicted bound. Test every j separately.
  let prec=0;
  for(let n=2*N-2;n<m;n++)prec+=h(n)+2;
  for(let j=1;j<=s;j++)assert(3*prec*j+low2(s-j,a,C)>=L);
  const p=v2(d),q=v3(d);
  assert(3*p>=L && 3*q>=R);
  return {H,C,N,s,p,q,min2:Math.ceil(L/3),min3:Math.ceil(R/3)};
}
module.exports={v2,v3,minor,trajectory,low2,low3};
if(require.main===module){
assert(3n**5n<2n**8n && 8*116<5*189);
// Fourth phase test: rank 2 is not true for a generic order-four skew mask.
const u=[1n,2n,4n,8n];
const ex=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>
  [0n,1n,0n,-1n][(i-j+4)%4]*u[(i+j)%4]));
assert.equal(minor(ex)[0],4);
let count=0;
for (const [H,C] of [[[0,0,0],1],[[3,1,5],1],[[6,13,18],18],[[2,0,1],2],[[3,3,4],3],[[6,6,6],6]]){
  for (const N of [6,9,12,15,18])for(const end of [1,7]){
    const result=test(H,C,N,end);
    count++;
    if(N===18 && end===1)console.log(result);
  }
}
console.log('Passed',count,'finite skew determinant checks.');
}
