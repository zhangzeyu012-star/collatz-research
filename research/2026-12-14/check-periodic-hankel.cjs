// Exact checks for h[n+L] = h[n]+C, including nonmonotone patterns.
// Run with node check-periodic-hankel.cjs
'use strict';
const assert=require('node:assert/strict');
const pow=(p,k)=>BigInt(p)**BigInt(k);
const v=(x,p)=>{
  assert(x!==0n);let j=0;
  if(p===2)return (x&-x).toString(2).length-1;
  while(x%3n===0n){x/=3n;j++;}
  return j;
};
function bareiss(a){
  let prev=1n,sign=1n;
  for(let k=0;k<a.length-1;k++){
    if(!a[k][k]){
      const t=a.findIndex((r,i)=>i>k&&r[k]!==0n);
      if(t<0)return 0n;
      [a[k],a[t]]=[a[t],a[k]];sign=-sign;
    }
    for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++){
      const b=a[i][j]*a[k][k]-a[i][k]*a[k][j];
      assert.equal(b%prev,0n);a[i][j]=b/prev;
    }
    prev=a[k][k];
  }
  return sign*a.at(-1).at(-1);
}
function realPath(h,m,mixed){
  // Work backwards from x_m = 1 mod 8. Lift to the unique starting class.
  let x=1n, mod=8n;
  for(let i=m-1;i>=0;i--){
    const w=(mixed?'12':'1').repeat(h(i))+'2';
    for (const a of [...w].reverse()){
      const p=pow(2,Number(a));mod*=p;
      // 3 inverse modulo a power of two.
      const u=(mod%3n===1n?2n*mod+1n:mod+1n)/3n;
      x=((p*x-1n)*u)&(mod-1n);
    }
  }
  const y=()=>mixed?-(2n*x+7n):-2n*x-1n;
  const Y=[y()];
  for(let i=0;i<m;i++){
    for(const letter of (mixed?'12':'1').repeat(h(i))+'2'){
      const z=3n*x+1n,c=Number(letter);
      assert.equal(v(z,2),c);
      x=z>>BigInt(c);
    }
    Y.push(y());
    assert.equal((Y[i]-(mixed?3n:1n))*pow(3,(mixed?2:1)*h(i)+1),
      Y[i+1]*pow(2,(mixed?3:1)*h(i)+2));
  }
  assert.equal(x%8n,1n);
  return Y;
}
function test(H,C,s,mixed=false){
  const L=H.length,g=L*L-L+1;
  const p=mixed?3:1,d=mixed?2:1;
  const h=i=>H[((i%L)+L)%L]+C*Math.floor(i/L);
  const m=k=>k%L===0?1:L;
  const Y=realPath(h,5*s,mixed);
  const det=bareiss(Array.from({length:s},(_,i)=>Y.slice(i,i+s)));
  assert(det!==0n);
  // Exact two-adic bound using the smallest phase offset (in units of 1/L).
  const a=Math.min(...H.map((x,i)=>L*(p*x+2)-p*C*i));
  assert(a>=0);
  const modes=[];
  for(let k=0;modes.length<s;k++)for(let j=0;j<m(k);j++)modes.push(k);
  const low2=modes.slice(0,s).reduce((sum,k,i)=>sum+
    a*k+p*C*k*(k-1)/2+2*p*C*k*(s-1-i),0);
  // Finite approximation must match each entry past the bound.
  let precision=0;
  for(let i=2*s-2;i<5*s;i++)precision+=p*h(i)+2;
  // Check the needed minor precision by comparing successive bounds.
  const delta=modes.slice(0,s-1).reduce((sum,k)=>sum+2*p*C*k,0)
    +a*modes[s-1]+p*C*modes[s-1]*(modes[s-1]-1)/2;
  assert(precision*L>delta);
  // If n<K, the homogeneous remainder stops at n, not K.
  // Using the nonpositive lower envelope works on both sides of n=K.
  const b=Math.min(0,...H.map((x,i)=>L*(d*x+1)-d*C*i));
  let low3=0;
  for(let j=0;j<s;j++){
    const K=L*Math.floor(j/g);
    let cost=0;
    for(let k=1;k<=K;k++)cost+=m(k)*(K-k);
    low3+=b*K+d*C*((s-1)*K-K*(K+1)/2-cost);
  }
  const v2=v(det,2),v3=v(det,3);
  assert(L*v2>=low2 && L*v3>=low3);
  return {H,C,s,v2,v3,min2:Math.ceil(low2/L),min3:Math.ceil(low3/L)};
}
assert(pow(3,7)<pow(2,13));
let count=0;
for(const [H,C] of [[[6],6],[[1,4],1],[[6,13],12],[[3,1,5],1],
  [[6,13,18],18],[[4,4,4],1],[[5,2,1],3]]){
  for(const s of [4,7,10,14]){
    const out=test(H,C,s);count++;
    if(s===14)console.log(out);
  }
}
for(const s of [4,7,10,14]){
  const result=test([3,1,5],1,s,true);
  count++;
  if(s===14)console.log('Template 12:',result);
}
console.log('Passed',count,'integer determinant tests.');
