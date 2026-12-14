'use strict';
const {E4,E6,Rp,rate}=require('./check-binary-mixed.cjs');
const assert=require('node:assert/strict');
let count=0;
for(let d=1;d<=7;d++)for(let mask=0;mask<2**d;mask++){
  const s=Array.from({length:d},(_,i)=>(mask>>i&1)+1).join('');
  const e=[0];for(const h of s)e.push(e.at(-1)+Number(h));
  const values=[];
  for(let f=0;f<2**d;f++){
    const b=e.slice(0,d).map((z,i)=>z+(f>>i&1));
    if(b.some((z,i)=>i&&(z<=b[i-1]||z>b[i-1]+2)))continue;
    values.push(b.reduce((v,z)=>3*v+2**z,0));
  }
  const r=new Map(),t=new Map();
  for(let a of values)for(let b of values){
    r.set(a-b,(r.get(a-b)||0)+1);
    for(let c of values){
      let u=(a+b+c)%2**e[d];
      t.set(u,(t.get(u)||0)+1);
    }
  }
  const sq=m=>[...m.values()].reduce((a,b)=>a+BigInt(b)**2n,0n);
  assert.equal(rate(sq(r),d),E4(s));assert.equal(rate(sq(t),d),E6(s));
  const moment=[...r.values()].reduce((a,b)=>a+b**2.6,0);
  assert.equal(rate(BigInt(Math.ceil(moment)),d),Rp(s));
  count++;
}
function inv(a,m){
  let r=0n,s=1n,b=m;
  while(a){const q=b/a;[b,a]=[a,b-a*q];[r,s]=[s,r-q*s];}
  assert.equal(b,1n);return (r%m+m)%m;
}
let checks=0;
for(let m=1;m<=15;m++)for(let k=-1;k<=1;k++){
  const j=Math.round(m*Math.log2(3));
  const l=3n**BigInt(m),c1=2n**BigInt(j+k),d=2n**BigInt(j-k);
  const q=2n**BigInt(8*j),q4=2n**BigInt(2*j),u=-inv(q,l*l),v=inv(l**8n,q4);
  assert.equal((inv(l*l,q)*(l*l)-1n-u*q)%(q*l*l),0n);
  assert.equal((-u*c1*d-inv(q/c1/d,l*l))%(l*l),0n);
  assert.equal((l*l*v-inv(l**6n,q4))%q4,0n);
  for(let t=-120;t<=120;t++){
    const a=((BigInt(t)*inv(l,d))%d+d)%d,b=(BigInt(t)-l*a)/d;
    assert.equal(BigInt(t),l*a+d*b);checks++;
  }
}
console.log({count,checks});
