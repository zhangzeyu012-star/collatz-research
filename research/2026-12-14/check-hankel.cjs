// node check-hankel.cjs. All bounds and determinant tests use exact integers.
'use strict';
const assert=require('node:assert/strict');
const pow2=n=>1n<<BigInt(n);
const pow3=n=>3n**BigInt(n);
const tri=n=>n*(n-1)/2;
function inverseOdd(a,bits){
  let x=1n;
  for(let prec=1;prec<bits;prec*=2)
    x=(x*(2n-a*x))&(pow2(Math.min(bits,2*prec))-1n);
  return x;
}
function v2(x){
  assert(x!==0n);
  return (x&-x).toString(2).length-1;
}
function determinantVal(A,bits){
  const mask=pow2(bits)-1n;
  let total=0;
  for(let j=0;j<A.length;j++){
    let p=-1,v=bits;
    for(let i=j;i<A.length;i++) {
      const x=A[i][j]&mask;
      if(x && v2(x)<v){p=i;v=v2(x);}
    }
    assert(p>=0 && total+v<bits);
    total+=v;
    [A[p],A[j]]=[A[j],A[p]];
    const oddInv=inverseOdd(A[j][j]>>BigInt(v),bits);
    for(let i=j+1;i<A.length;i++){
      const t=((A[i][j]>>BigInt(v))*oddInv)&mask;
      for(let h=j;h<A.length;h++)
        A[i][h]=(A[i][h]-t*A[j][h])&mask;
      assert.equal(A[i][j],0n);
    }
  }
  return total;
}
// Independent fraction-free determinant for small matrices.
function bareiss(A){
  let prev=1n;
  for(let j=0;j<A.length-1;j++){
    for(let i=j+1;i<A.length;i++)for(let h=j+1;h<A.length;h++){
      const val=A[j][j]*A[i][h]-A[i][j]*A[j][h];
      assert.equal(val%prev,0n);
      A[i][h]=val/prev;
    }
    prev=A[j][j];
  }
  return A.at(-1).at(-1);
}
function test(k,h0,step,end){
  const m=3*k, s=k+1, a=h0+2;
  const A=m*a+step*tri(m);
  const bits=A+4, mask=pow2(bits)-1n;
  // Fix x_m = end (mod 8) and lift the inverse odd branches modulo 2^(A+4).
  let u=-2n*BigInt(end)-1n;
  for(let n=m-1;n>=0;n--){
    const h=h0+step*n;
    u=(1n+(((u*inverseOdd(pow3(h+1),bits))&mask)<<BigInt(h+2)))&mask;
  }
  let x=((-u-1n)&mask)/2n;
  const x0=x;
  assert(x>1n);
  const Y=[-2n*x-1n];
  for(let n=0;n<m;n++){
    const h=h0+step*n;
    // Verify actual odd-map costs using 3*x+1, independent of the series.
    for(let i=0;i<=h;i++) {
      const y=3n*x+1n;
      assert.equal(v2(y),i<h?1:2);
      x=y>>(i<h?1n:2n);
    }
    Y.push(-2n*x-1n);
    assert.equal((Y[n]-1n)*pow3(h+1),pow2(h+2)*Y[n+1]);
  }
  assert.equal(x%8n,BigInt(end));
  const V=a*tri(s)+step*s*k*(k-1)/2;
  const rows=()=>Array.from({length:s},(_,i)=>Y.slice(i,i+s));
  assert.equal(determinantVal(rows(),V+1),V);
  if(k<=7)assert.equal(v2(bareiss(rows())),V);
  if(h0===6 && step===6)
    assert((2n*x0+1n+2n*BigInt(k))*BigInt(s)*pow3(k*(4*k+6))>=pow2(k*(7*k+8)));
  return V;
}
let checks=0;
for(const [h0,step] of [[0,1],[2,3],[6,6],[9,6],[3,11]]){
  for(let k=1;k<=12;k++)for(const end of [1,7]){test(k,h0,step,end);checks++;}
}
console.log('Independent block and valuation checks passed:',checks);
for(const k of [20,50,100]){
  const lower=((pow2(k*(7*k+8))-1n)/(BigInt(k+1)*pow3(k*(4*k+6)))-1n-2n*BigInt(k))/2n+1n;
  console.log({blocks:3*k,minimumBits:lower.toString(2).length,
    verifiedValuation:k===20?test(k,6,6,1):'bound only'});
}
