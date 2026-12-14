'use strict';
// node check-signed-convolution.cjs
// The local norm test uses integers only, including the bounds for the
// nonintegral exponent 20/3. Printed decimals are for reading only.
const assert=require('node:assert/strict');
const step=x=>x%2?(3*x+1)/2:x/2;
const K=250n**3n,U=1000000n;
const H=Array.from({length:16},(_,x)=>{
  let a=1n;
  for(let i=0;i<3;i++){a*=x%2?289n:211n;x=step(x);}
  return x%2?a:-a;
});
for(let i=0;i<8;i++)assert.equal(H[i],-H[i+8]);
console.log('kernel',H.slice(0,8).map(Number));
const lim=945594n;
const tables=[
  [1n,[945594n,686559n,642557n,619637n,550274n,428905n,428905n,347608n]],
  [4n,[945594n,624929n,584332n,584332n,510925n,477500n,446182n,337132n]]
];
const cache=new Map();
function upperPow(x){
  if(x<0n)x=-x;
  if(!x)return 0n;
  if(cache.has(x))return cache.get(x);
  const a=x**20n;
  let v=1n<<BigInt(Math.ceil(a.toString(2).length/3));
  for(;;){
    const w=(2n*v+a/(v*v))/3n;
    if(w>=v)break;
    v=w;
  }
  if(v**3n<a)v++;
  assert((v-1n)**3n<a&&v**3n>=a);
  cache.set(x,v);return v;
}
for(const [d,row] of tables){
  assert.equal(lim,row[0]);
  let count=0;
  const max=Array(9).fill(0n),col=H.slice(0,8).map(v=>v*d);
  function visit(i,j){
    if(i===8){
      const sum=col.reduce((a,v)=>a+upperPow(v),0n);
      if(sum>max[j])max[j]=sum;
      count++;return;
    }
    visit(i+1,j);
    for(let t=0;t<8;t++)col[t]+=H[i+t];
    visit(i+1,j+1);
    for(let t=0;t<8;t++)col[t]-=2n*H[i+t];
    visit(i+1,j+1);
    for(let t=0;t<8;t++)col[t]+=H[i+t];
  }
  visit(1,1);
  assert.equal(count,3**7);
  // (sum |v|^(20/3))^(3/20) / (K * 8^(47/180)) <= bound / U.
  let bound=(d-1n)*row[0];
  for(let j=1;j<=8;j++){
    bound+=row[j-1];
    assert(max[j]**27n * U**180n <= (K*bound)**180n * 8n**47n);
  }
  const s=row.slice();
  if(d===1n){s[0]-=22400n;s[1]+=89600n;}
  const sum9=s.reduce((a,v)=>a+v**9n,0n);
  assert(sum9 < 952000n**9n);
  console.log('level',Number(d),count,'checks, l9',Number(sum9)**(1/9)/1e6);
}
// ((9/8-1)*(20/17-1)) = 3/136.
assert((156n*952n)**2n*136n < 3n*1000000n**2n);
assert(156n**2n*136n>3n*1000n**2n);
// Verify the signed row/column changes for all affine odd multipliers and
// translations mod 16 (including carry over the eighth residue).
for(let a=1;a<16;a+=2)for(let b=0;b<16;b++)
 for(let i=0;i<8;i++)for(let j=0;j<8;j++){
   const t=(a*i+b)%16,u=a*j%16;
   assert.equal(H[(a*(i+j)+b)%16],(t>=8?-1n:1n)*(u>=8?-1n:1n)*H[t%8+u%8]);
 }
// Bounds for real constants using 10^-32 outward rounding.
const D=10n**32n;
const div=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
const up=(a,b)=>-div(-a,b);
const C=(a,b=1)=>[div(D*BigInt(a),BigInt(b)),up(D*BigInt(a),BigInt(b))];
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-d,b-c];
const mul=([a,b],[c,d])=>{
  const t=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);
  return [div(t[0],D),up(t[3],D)];
};
const quot=(x,[c,d])=>{assert(c>0n);return mul(x,[div(D*D,d),up(D*D,c)]);};
const greater=([a,b],[c,d])=>assert(a>d);
const one=C(1);
function log(x) {
  assert(x[0]>=D&&x[1]<=3n*D);
  const t=quot(sub(x,one),add(x,one)),s=mul(t,t);
  let v=t,res=C(0);
  for(let i=0;i<80;i++) {
    res=add(res,quot(v,C(2*i+1)));
    v=mul(v,s);
  }
  return add(mul(C(2),res),[0n,1n]);
}
const log2=x=>quot(log(x),log(C(2)));
const lambda=log2(C(3)),p=quot(one,lambda),q=sub(one,p);
const g=log2(quot(p,q)), alpha=quot(g,lambda);
const sigma=add(mul(p,log2(quot(one,p))),mul(q,log2(quot(one,q))));
const beta=C(1,9),zeta=C(3,20),rho=C(156,1000);
const B=sub(one,beta),Z=sub(one,zeta),rho2=mul(rho,rho);
const a=mul(C(1,2),log2(quot(add(one,rho),sub(one,rho))));
const twoPa=mul(mul(C(2),p),a);
const profit=sub(sub(twoPa,a),mul(C(1,2),log2(quot(one,sub(one,rho2)))));
const c=mul(C(1,2),sub(add(beta,zeta),profit));
function tangent(r,w){
  const l=log2(quot(r,sub(one,r)));
  return [mul(w,sub(log2(quot(one,sub(one,r))),mul(p,l))),mul(w,mul(p,l))];
}
const [I1,A1]=tangent(C(6513853,1e7),B),[I2,A2]=tangent(C(63100682,1e8),Z);
const diff=mul(C(1,2),sub(I1,I2)),E=add(mul(C(1,2),add(I1,I2)),c);
const cu=add(sub(sub(A2,A1),diff),c),cv=sub(add(add(diff,c),twoPa),A2);
const ch=sub(add(add(mul(C(2),c),twoPa),beta),add(cu,cv));
greater(C(0),cu);greater(C(0),cv);greater(C(617,1000),ch);
greater(C(936250971,1e9),E);greater(E,C(936250970,1e9));
greater(E,sub(sigma,mul(alpha,C(3,100))));
greater(add(E,mul(C(617,1000),C(11,100))),one);
greater(C(936252,1e6),add(E,C(1017,1e9)));
for(const [key,v] of Object.entries({E,cu,cv,ch,profit}))console.log(key,v.map(x=>Number(x)/1e32));
