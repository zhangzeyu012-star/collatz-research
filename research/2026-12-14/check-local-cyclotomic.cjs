// node check-local-cyclotomic.cjs
'use strict';
const assert=require('node:assert/strict');
const {minor,trajectory,v2,v3}=require('./check-skew3.cjs');
const abs=x=>x<0n?-x:x;
function gcd(x,y){while(y)[x,y]=[y,x%y];return abs(x)}
class Q {
  constructor(a,b=1n){
    a=BigInt(a); b=BigInt(b); assert(b>0n);
    const d=gcd(a,b);this.n=a/d; this.d=b/d;
  }
  add(x){x=q(x);return q(this.n*x.d+x.n*this.d,this.d*x.d)}
  sub(x){return this.add(q(x).mul(-1))}
  mul(x){x=q(x);return q(this.n*x.n,this.d*x.d)}
  div(x){x=q(x);return q(this.n*x.d,this.d*x.n)}
  pow(n){return q(this.n**BigInt(n),this.d**BigInt(n))}
  gt(x){return this.sub(x).n>0n}
  valueOf(){return Number(this.n)/Number(this.d)}
}
function q(a,b){return a instanceof Q?a:new Q(a,b)}
const c=j=>j+Math.ceil(j/2);
function constants(){
  assert(2n**1584n<3n**1000n && 3n**1000n<2n**1585n);
  let zeta=q(1,20), sum=q(0);
  for(let j=1;j<=20;j++)zeta=zeta.add(q(1,j*j));
  for(let j=1;j<=80;j++)sum=sum.add(q(1,c(j)**2));
  assert(q(165,100).gt(zeta));
  assert(sum.div(q(99,10)).gt(q(52,1000)));
  const m=q(103,50);
  for(const [l,s,target] of [[q(13,17),q(14,25),293],[q(17,20),q(81,170),260]]){
    const h=q(1).div(l).sub(l).div(2), k=s.sub(h), z=k.add(l).sub(h);
    assert(z.gt(k)&&k.gt(0)&&h.gt(0)&&m.gt(z.add(s.mul(2))));
    if(target===260)assert.equal(z.sub(1).n,0n);
    else assert(q(26,100).gt(q(1).sub(z.pow(2)).mul(q(585,2000))));
    const f=u=>z.mul(u.pow(2)).add(u.pow(3)).div(2)
      .add(m.pow(2).mul(s.sub(u)).div(2))
      .sub(z.add(s.mul(2)).pow(3).sub(z.add(u.mul(2)).pow(3)).div(12));
    const fp=u=>u.pow(2).mul(7).add(z.mul(u).mul(6)).add(z.pow(2)).sub(m.pow(2)).div(2);
    let a=q(0),b=s;
    assert(q(0).gt(fp(a))&&fp(b).gt(0));
    for(let i=0;i<20;i++){
      const mid=a.add(b).div(2);
      if(fp(mid).gt(0))b=mid;else a=mid;
    }
    const A=f(a).add(fp(a).mul(b.sub(a))); // lower tangent
    const B=z.add(h.mul(2)).mul(k.pow(2)).div(2).add(k.pow(3).div(6))
      .add(h.mul(z.add(h).pow(2).sub(1)).div(2));
    const R=z.add(s.mul(2)).pow(3).sub(z.pow(3)).div(12).sub(s.div(2));
    assert(R.gt(0));
    const bound=A.add(B.add(s.pow(3).mul(q(52,1000))).mul(q(1584,1000)))
      .sub(R.mul(q(585,1000))).div(s);
    assert(bound.gt(q(target,1000)));
    console.log({z:+z,s:+s,h:+h,k:+k,A:+A,B:+B,lower:+bound});
  }
}
function cyclo(N,mu){
  const forms=[0n];let factor=1n;
  for(let d=1;2*d<N;d++){
    let term=3n**BigInt(mu*d)-2n**BigInt(mu*d);
    for(let b=1;b<d;b++)if(d%b===0){assert.equal(term%forms[b],0n);term/=forms[b]}
    forms.push(term);
    for(let j=1;c(j)*d<N;j++)factor*=term**BigInt(N-c(j)*d);
  }
  return factor;
}
// Independent checks. At the virtual negative indices clear only powers of 3.
function test(H,mu,N,offset,terminal){
  const len=2*N-2-offset, f=i=>H+mu*i;
  const Y=trajectory(f,len,terminal);
  assert(f(-offset)>0);
  let e=0;for(let i=-offset;i<0;i++)e+=f(i)+1;
  const D=3n**BigInt(e), Z=Y.map(y=>y*D);
  for(let i=-1;i>=-offset;i--){
    const a=(Z[0]<<BigInt(f(i)+2)), b=3n**BigInt(f(i)+1);
    assert.equal(a%b,0n);Z.unshift(D+a/b);
  }
  const list=Array.from({length:N},(_,i)=>i);
  const [rank,det]=minor(list.map(i=>list.map(j=>Z[i+j])));
  assert.equal(rank,N);
  const factor=cyclo(N,mu);assert.equal(det%factor,0n);
  // Exact lower bound by enumerating the number of regular columns.
  let low2=Infinity;
  for(let u=0;u<=N;u++){
    let val=0;
    for(let j=0;j<u;j++)
      val+=j*(f(-offset+2*(u-1-j))+2)+mu*j*(j-1)/2;
    for(let i=u;i<N;i++)for(let j=2*i-offset;j<len;j++)val+=f(j)+2;
    low2=Math.min(low2,val);
  }
  assert(v2(det)>=low2);
  // 3-adic bound via a discrete lower line through the residual quadratic.
  const K=Math.max(1,Math.floor(N/2));
  const cost=(n,k)=>k*(f(n)+1)-mu*k*(k+1)/2;
  let low3=-Infinity;
  for(let p=0;p<=N;p++){
    const t=p-offset,slope=f(t)+1;
    if(slope<mu*K)continue;
    let worst=Infinity;
    for(let w=0;w<=N;w++){
      let val=w*(cost(t,t)+(w-1-p)*slope);
      for(let i=0;i<N-w;i++){
        const n=2*(N-1-i)-offset;
        val+=Math.min(cost(n,Math.min(i+1,K)),cost(n,K));
      }
      worst=Math.min(worst,val);
    }
    low3=Math.max(low3,worst);
  }
  const x=v2(det),y=v3(det)-e*N;
  assert(y>=low3);
  return {H,mu,N,offset,x,low2,y,low3,cycloBits:factor.toString(2).length};
}
constants();
let count=0;
for(const mu of [1,2,5])for(const N of [6,9,13,17])for(const offset of [0,Math.floor(2*N/5)])
  for(const end of [1,5]){
    const result=test(2*mu*N+1,mu,N,offset,end);count++;
    if(mu===2&&N===17&&offset>0&&end===5)console.log(result);
  }
console.log('exact finite cases',count);
