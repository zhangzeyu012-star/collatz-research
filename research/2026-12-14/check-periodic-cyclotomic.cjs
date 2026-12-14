'use strict';
const assert=require('node:assert/strict');
const {minor}=require('./check-skew3.cjs');
const four=[0,1,2,3];
function masks(){
  const perms=[];
  for(const a of four)for(const b of four)for(const c of four)for(const d of four)
    if(new Set([a,b,c,d]).size===4)perms.push([a,b,c,d]);
  let matching=0, survivors=0;
  for(let mask=0;mask<65536;mask++){
    const bit=(i,j)=>(mask>>(4*i+j))&1;
    if(!perms.some(p=>p.every((j,i)=>bit(i,j))))continue;
    matching++;
    // Weaker constraints than the proof. Allow one changed position.
    const ok=transpose=>{
      const row=four.map(i=>four.map(j=>transpose?bit(j,i):bit(i,j)).join(''));
      for(const d of [0,1]){
        const z=four.filter(i=>row[i][(4+d-i)%4]==='0');
        if(z.length<2 || z.length===2&&row[z[0]]!==row[z[1]])return false;
      }
      return four.every(i=>four.every(j=>row[i]===row[j]||
        four.every(k=>row[i][k]==='1'||row[j][k]==='1')));
    };
    if(ok(false)&&ok(true))survivors++;
  }
  assert.equal(matching,37823);assert.equal(survivors,0);
  console.log({matching,survivors});
}
// Build an integral solution Y_n=1+r_n Y_{n+1} on a finite interval.
// These test the algebra and need not be actual Collatz trajectories.
function run(H,C,p,d,N){
  const L=H.length, pairs=[];
  let modulus=1n;
  for(let i=0;i<2*N-2;i++){
    const h=BigInt(H[i%L]+C*Math.floor(i/L));
    const a=2n**(BigInt(p)*h+2n),b=3n**(BigInt(d)*h+1n);
    modulus*=a;pairs.push([a,b]);
  }
  let A=1n,B=0n;
  for(const [a,b] of pairs){B=(B-A)*b;A*=a}
  // Forward recursion Y_i=(g_i*Y_0+B_i)/A_i, g_i odd.
  const g=pairs.reduce((g,[,b])=>g*b,1n);
  let inv=1n;
  for(let u=2n;u<modulus;u*=u)inv=(inv*(2n-inv*g))&(modulus-1n);
  assert.equal((g*inv)%modulus,1n);
  const Y=[((-B*inv)&(modulus-1n))-modulus];
  for(const [a,b] of pairs){
    const t=(Y.at(-1)-1n)*b;assert.equal(t%a,0n);Y.push(t/a);
  }
  const [rank,det]=minor(Array.from({length:N},(_,i)=>Y.slice(i,i+N)));
  assert.equal(rank,N);
  const factors=[0n];let product=1n;
  for(let b=1;2*b*L<N;b++){
    let t=3n**BigInt(C*d*b)-2n**BigInt(C*p*b);
    assert(t>0n);
    for(let j=1;j<b;j++)if(b%j===0){assert.equal(t%factors[j],0n);t/=factors[j]}
    factors.push(t);
    for(let j=1;;j++){
      const e=N-(j+Math.ceil(j/2))*L*b;if(e<=0)break;
      product*=t**BigInt(e);
    }
  }
  assert.equal(det%product,0n);
  return product.toString(2).length;
}
masks();
// rho=13/4 gives A=20/169, B=76/867. Check the example with lambda=317/200.
const a=169n,b=867n;
assert(15n*200n*(2n*a+60n)*b*1000n>13n*317n*a*(2n*b*1000n-3n*76n*1000n-39n*b));
for(const [H,C,p,d,N] of [
  [[3,1],2,1,1,20],[[1,3,2],2,3,2,20],[[2,1,3,1],1,15,13,17],
  [[1,1,1,2],1,1,1,26],[[2,3,1,4,1],1,3,2,23]
])console.log({L:H.length,C,p,d,N,bits:run(H,C,p,d,N)});
