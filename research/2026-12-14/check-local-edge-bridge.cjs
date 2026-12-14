// node check-local-edge-bridge.cjs
'use strict';
const assert=require("node:assert/strict");
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
function go(x,j){while(j-->0)x=T(x);return x;}
const mod=(x,m)=>((x%m)+m)%m;
function inv(a,m){
  if(m===1n)return 0n;
  let [x,y,u,v]=[mod(a,m),m,1n,0n];
  while(y){const q=x/y;[x,y,u,v]=[y,x%y,v,u-q*v];}
  assert.equal(x,1n);
  return mod(u,m);
}
const two=j=>1n<<BigInt(j), three=j=>3n**BigInt(j);
function F(w){
  let v=0n;
  for(let j=0;j<w.length;j++)if(w[j])v=3n*v+two(j);
  return v;
}
let tests=0,maxBits=0,pairs=0;
function test(M,r){
  let t=0,p=0,R=r,m=M;
  while(m%2n===0n){m/=2n;t++;p+=Number(R%2n);R=T(R);}
  m*=three(p);
  let c=m,e=0;
  while(c%3n===0n){c/=3n;e++;}
  const b=Number(c-1n);
  // Representative return with h/k near log_3(2).
  const k=Math.ceil((e+b+3)*Math.log(3)/Math.log(2));
  const h=Math.round(k*Math.log(2)/Math.log(3));
  const P=three(e+1),V=mod((P-two(e+1))*inv(two(e+1),P),P);
  let u=Math.max(1,b+h+1-k),init=u;
  while(mod(V*two(u)-3n*R-1n,P)!==0n)u++;
  assert.ok(u-init<2*3**e);
  const w=[];
  for(let i=0;i<b;i++)w.push(1,0);
  for(let i=0;i<h-e-b;i++)w.push(1);
  while(w.length<u+k-e-1)w.push(0);
  for(let i=0;i<=e;i++)w.push(1);
  assert.equal(w.length,k+u);
  assert.equal(w.reduce((x,y)=>x+y,0),h+1);
  const f=F(w);
  const sums=new Map([[0n,0n]]);
  for(let i=0;i<b;i++){
    const delta=three(h-i)*two(i*2);
    for(const [x,mask] of [...sums]){
      const z=mod(x+delta,c);
      if(!sums.has(z))sums.set(z,mask|two(i));
    }
  }
  assert.equal(BigInt(sums.size),c);
  const goal=mod((3n*R+1n)*two(k)-three(h+1)*R-f,c);
  const mask=sums.get(goal);
  for(let i=0;i<b;i++)if(mask&two(i)){w[2*i]=0;w[2*i+1]=1;}
  const fx=F(w),pm=three(h+1)*m,den=two(k+u);
  const base=mod((three(h+1)*R+fx)*inv(den,pm),pm);
  assert.equal(mod(base*two(u)-3n*R-1n,3n*m),0n);
  for(const j of [1000n,1001n,1234n]){
    const z=base+j*pm;
    const X=(den*z-fx)/three(h+1),Y=(two(u)*z-1n)/3n;
    assert.equal(mod(X-R,m),0n);assert.equal(mod(Y-R,m),0n);
    const x=r+M*((X-R)/m), y=r+M*((Y-R)/m);
    assert.equal(go(x,t),X);assert.equal(go(y,t),Y);
    assert.equal(go(x,t+k+u),z);assert.equal(go(y,t+u),z);
    maxBits=Math.max(maxBits,x.toString(2).length);pairs++;
  }
  tests++;
}
for(let M=1n;M<=64n;M++)for(let r=0n;r<M;r++)test(M,r);
for(let i=0n;i<10000n;i++)assert.equal(go(8n*i+4n,3),go(8n*i+5n,3));
console.log({tests,pairs,maxBits});

