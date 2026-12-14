// node check-power-window.cjs
// Finite identities for prescribed prefixes, critical clocks and the grouped sieve.
'use strict';
const assert=require('node:assert/strict');
const T=x=>(x%2?3*x+1:x)/2;
const gcd=(x,y)=>y?gcd(y,x%y):x;
const mod=(x,n)=>(x%n+n)%n;
function steps(x,count){while(count--)x=T(x);return x;}
const L2=Math.log(2),L3=Math.log(3),kap=L2-L3/2;
let points=0,intervals=0,maxError=0;
for(let X of [2003,10007]) for(let [a,c] of [[1,0],[5,2],[9,-1]])for(let k of [1,4,7])for(let q of [1,3,7]){
  let D=q*2**k;
  for(let z=0;z<D;z++){
    let num=0,w0=0,p=0,r=0,u=a*(D+z)+c;
    for(let j=0;j<k;j++){let e=u%2;p+=e;r=e?(3*r+1)/2:r/2;u=T(u);}
    let h=a*q*3**p,Y=a*X*3**p/2**k,off=c*3**p/2**k+r;
    let N=Math.log(X)/kap;
    let err=Math.abs(Math.log(Y)/kap-(N-k+L3/(2*kap)*(2*p-k)+Math.log(a)/kap));
    maxError=Math.max(maxError,err);
    for(let x=X+mod(z-X,D);x<2*X;x+=D){
      const w=steps(a*x+c,k);
      if(num===0)w0=w;
      assert.equal(w,w0+num*h);
      assert.ok(w>=Y+off&&w<2*Y+off);
      num++;points++;
    }
    assert.ok(w0-h<Y+off && w0+num*h>=2*Y+off);intervals++;
  }
}
assert.ok(maxError<1e-12);
const prime=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;};
function choose(n,k){
  let v=1;
  for(let i=0;i<k;i++)v=v*(n-i)/(i+1);
  return v;
}
const results=[];
let tested=0,checks=0,rough=0,slow=0,deficient=0;
for(let [M,R] of [[14,4],[16,4],[18,5],[19,5],[20,4]]){
  const k=Math.floor(M/R), X=2**M,z=2**k,N=X/(2*z);
  const idx=[0,Math.floor(k/2),k];
  const P=Array.from({length:z-1},(_,j)=>j+2).filter(prime);
  const groups=[];
  for(let v=z;v>=2;v=Math.sqrt(v))groups.push(P.filter(p=>p>Math.sqrt(v)&&p<=v));
  const value=(n,i)=>2**(k+1-i)*3**i*n-1;
  for(let p of P){
    const roots=new Set();
    for(let j=0;j<p;j++)if(idx.some(i=>value(j,i)%p===0))roots.add(j);
    assert.ok(!roots.has(0)&&roots.size<=3);
    for(let n=N+1;n<=2*N;n++) {
      assert.equal(roots.has(n%p),idx.some(i=>value(n,i)%p===0));checks++;
    }
  }
  let count=0,late=0;
  for(let n=N+1;n<=2*N;n++){
    let x=value(n,0),w=x;
    for(let i=0;i<=k;i++){assert.equal(w,value(n,i));assert.ok(w%2===1);w=T(w);}
    assert.equal(w,3**(k+1)*n-1);
    const b=p=>idx.some(i=>value(n,i)%p===0);
    const good=+(!P.some(b));
    // Deliberately short truncations so the two Bonferroni bounds can differ.
    const U=[],D=[];
    for(let [j,G] of groups.entries()){
      let cnt=G.filter(b).length,h=2*j+2,val=0;
      for(let l=0;l<=h;l++)val+=(-1)**l*choose(cnt,l);
      U.push(val);D.push(choose(cnt,h+1));
    }
    const upper=U.reduce((a,v)=>a*v,1);
    let lower=upper;
    for(let i=0;i<D.length;i++)lower-=D[i]*U.reduce((a,v,j)=>i===j?a:a*v,1);
    assert.ok(lower<=good&&good<=upper);
    if(lower!==upper)deficient++;
    tested++;
    if(!good)continue;
    count++;
    for(let i of idx)assert.ok(value(n,i)<(z+1)**(2*R+1));
    let hit=0;
    while(w!==1 && hit<=7*M){assert.ok(Number.isSafeInteger(w*3+1));w=T(w);hit++;}
    if(hit+k+1>7*M)late++;
  }
  results.push({M,R,k,N,count,late});
  rough+=count;slow+=late;
}
console.log({points,intervals,maxError,checks,tested,rough,slow,deficient,results});

