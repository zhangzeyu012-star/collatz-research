// Run with node check-skew4.cjs. Exact arithmetic for all inequalities.
'use strict';
const assert=require('node:assert/strict');
const {minor,trajectory,low2,low3,v2,v3}=require('./check-skew3.cjs');
const range=n=>Array.from({length:n},(_,i)=>i);
const four=range(4),matrix=f=>four.map(i=>four.map(j=>f(i,j)));
const two=n=>2n**BigInt(n),three=n=>3n**BigInt(n);
function checkSymbol(){
  // Multiply both sides by powers of 3 to compare at w=2/3.
  const gap=k=>three(k)-two(k);
  assert(2n*(two(2)*three(8)+two(10))*three(54)<gap(32)**2n);
  assert(2n*(two(2)*three(2)+two(4))*three(36)<(three(4)+two(4))**2n*gap(16)**2n);
  assert(4n*gap(8)**2n>three(17));
  assert(2n*(two(1)*three(4)+two(5))*gap(4)**2n>three(13));
}
function mask(nu){
  // t=A/B. Clear both the phase denominator and that of t+1/t.
  const k=Math.abs(nu);
  const [A,B]=nu>=0?[two(k),three(k)]:[three(k),two(k)];
  const p=[B,B,A,A];
  const M=matrix((i,j)=>BigInt(Math.sign(j-i))*
    ((i===1&&j===3)||(i===3&&j===1)?A*A+B*B:A*B));
  for(const k of four)assert.equal(minor(matrix((i,j)=>M[i][j]*p[(i+j+k)%4]))[0],2);
  return matrix((i,j)=>M[i][j]*p[(i+j)%4]);
}
function test(mu,H,nu,N,end){
  const h=i=>mu*i+H+[0,nu,0,-nu][i%4];
  const a=H+2-Math.abs(nu),b=Math.min(0,a-1);
  assert(a>=0 && four.every(i=>h(i)>=0));
  const n=4*N,Y=trajectory(h,n,end),D=mask(nu);
  const [s,det]=minor(range(N).map(i=>range(N).map(j=>D[i%4][j%4]*Y[i+j])));
  assert(s>=3 && s%2===0);
  const L=low2(s,a,mu),R=low3(s,b,mu);
  let prec=0;
  for(let i=2*N-2;i<n;i++)prec+=h(i)+2;
  for(let j=1;j<=s;j++)assert(j*prec+low2(s-j,a,mu)>=L);
  const x=v2(det),y=v3(det);
  assert(x>=L && y>=R);
  return {mu,H,nu,N,s,x,y,min2:L,min3:R};
}
function obstruction(){
  const v=[27n,18n,12n,8n];
  const T=four.map(i=>{
    const [a,b,c,d]=four.map(j=>v[(i+j)%4]);
    return [a*a*c,c**3n,a*d*d,a*b*b,b*c*d];
  });
  const w=[-6817n,2592n,1552n,7857n,-9409n];
  assert.equal(minor(T.map(row=>row.slice(0,4)))[0],4);
  for(const row of T)assert.equal(row.reduce((s,v,j)=>s+v*w[j],0n),0n);
  assert(w.every(x=>x!==0n)&&w[0]**2n!==w[1]**2n);
  for(const k of [1,3])assert.equal(minor(matrix((i,j)=>
    v[(i+j+k)%4]*(216n/v[(i+j)%4])))[0],4);
  // Test every support for perfect matching + all necessary local constraints.
  const perms=n=>n===0?[[]]:range(n).flatMap(a=>perms(n-1).map(p=>[a,...p.map(j=>j>=a?j+1:j)]));
  const perm4=perms(4),perm3=perms(3);
  let matchCount=0, survivors=0;
  for(let bits=0;bits<65536;bits++){
    const e=(i,j)=>!!(bits&(1<<(4*(i%4)+j%4)));
    if(!perm4.some(p=>p.every((j,i)=>e(i,j))))continue;
    matchCount++;
    let ok=true;
    for(const i of four)for(const j of four){
      const [A,D,E,F,G,C]=perm3.map(p=>p.every((b,a)=>e(i+a,j+b)));
      if(!(A===C && C===D && D===E && (A?(F||G):(F===G))))ok=false;
    }
    if(ok){survivors++;assert.equal(bits,65535);}
  }
  assert.equal(survivors,1);
  console.log({matchCount,survivors});
}
checkSymbol();obstruction();
for(let k=-12;k<=12;k++)mask(k);
let count=0;
for(const [mu,H,nu] of [[1,3,2],[1,4,-1],[1,3,0],[2,6,4],[2,6,5],[3,10,-8]]){
  for(const N of [6,9,12,15,16])for(const end of [1,7]){
    const out=test(mu,H,nu,N,end);
    if(N===16&&end===1)console.log(out);
    count++;
  }
}
console.log('Passed',count,'finite four-phase checks.');
