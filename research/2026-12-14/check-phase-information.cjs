'use strict';
const assert=require('node:assert/strict');
const ln=Math.log,a=ln(2),b=ln(3),kap=a-b/2;
const close=(x,y,t=1e-9)=>assert(Math.abs(x-y)<=t, [x,y].join(' vs '));
const T=x=>x%2?(3*x+1)/2:x/2;
const add=(m,k)=>m.set(k,1+(m.get(k)||0));
// Enumerate the unbiased walk independently of all trajectories.
function walk(X,n,R) {
  let dp=[1];
  for(let j=0;j<n;j++){
    const z=Array(j+2).fill(0);
    dp.forEach((v,k)=>{z[k]+=v/2;z[k+1]+=v/2});dp=z;
  }
  let tail=0,entropy=0;
  dp.forEach((p,k)=>{
    const u=ln(X)-a*n+b*k;
    if(u>ln(R)+1e-12)tail+=p;
    entropy+=p*Math.max(u,0);
  });
  return {tail,entropy};
}
let samples=0,cells=0,first=0,peak=0;
function run(X,n,R) {
  const groups=new Map(),end=new Map(),early=new Set();
  const paths=[];
  let survival=0,avgLow=0;
  for(let x=X;x<2*X;x++){
    let y=x,m=x,d=0,err=0,c=0n,D=1n,h=-1;
    for(let i=0;i<n;i++){
      if(y===5&&h<0){
        h=i;first++;
        close(err,ln(5/x)+a*i-b*d);
      }
      if(y%2){d++;err+=Math.log1p(1/(3*y));c=3n*c+D}
      D*=2n;y=T(y);m=Math.min(m,y);
      peak=Math.max(peak,y);assert(Number.isSafeInteger(y));
    }
    assert.equal(D*BigInt(y),3n**BigInt(d)*BigInt(x)+c);
    close(err,ln(y/x)+a*n-b*d,2e-12);
    assert(err<=n/(3*m)+1e-13);
    const key=d+':'+y;
    if(!groups.has(key))groups.set(key,{y,d,k:0,s:0,c:0,t:0,u:0,v:0});
    const g=groups.get(key);
    g.k++;g.s+=+(m>R);
    g.c+=Math.cos(R*err);g.t+=Math.sin(R*err);
    g.u+=Math.cos(-R*ln(x));g.v+=Math.sin(-R*ln(x));
    if(m<=R)early.add(key);
    add(end,y);paths.push([m,y,key]);
    survival+=+(m>R);avgLow+=ln(m)/X;samples++;
  }
  survival/=X;
  assert(early.size<=Math.floor(R)*(n+1)**2);
  let C=0,TV=0,pair=0;
  for(const {k,s,c,t,u,v} of groups.values()){
    close(Math.hypot(c,t)/k,Math.hypot(u,v)/k,1e-7);
    C+=Math.hypot(c,t)/X;
    TV+=Math.hypot(c-s,t)/X;
    pair+=(c*c+t*t)/(X*k);
    assert(s<=1+2*X*n/(3*R));
    cells++;
  }
  assert(Math.abs(C-survival)<=TV+1e-9);
  assert(pair<=C+1e-9&&pair+1e-9>=C*C);
  let H=0,Hdirect=0,A=0,theta=2;
  for(const [y,k] of end){
    H-=k/X*ln(k/X);
    if(y>2)A+=(k/X)**(1+theta/ln(n));
  }
  let Adirect=0;
  for(const [m,y,key] of paths){
    const I=ln(X/end.get(y));
    Hdirect+=I/X;
    if(y>2)Adirect+=Math.exp(-theta*I/ln(n))/X;
    assert(groups.get(key).k<=end.get(y));
  }
  close(H,Hdirect);close(A,Adirect);
  // All empirical thresholds in (1), using both types of output.
  for(const joint of [true,false]){
    const errors=paths.map(([m,y,key])=>Math.abs(ln(X/(joint?groups.get(key).k:end.get(y)))-ln(m)));
    errors.sort((a,b)=>b-a);
    for(let j=0;j<X;j++)assert((j+1)/X<=32*(n+1)**3*Math.exp(-errors[j]));
    if(!joint)assert(Math.abs(H-avgLow)<=errors.reduce((s,x)=>s+x,0)/X+1e-10);
  }
  const w=walk(X,n,R);
  console.log([X,n,R,...[w.tail,survival,C,TV,pair,w.entropy,H,A].map(x=>x.toFixed(6))].join(' '));
}
console.log('X n R walk survive phase groupedError pair walkMean entropy A2');
for(const X of [1024,8192,65536]){
  const R=Math.round(Math.sqrt(X));
  for(const n of [8,Math.round(ln(X/R)/kap),Math.round(ln(X)/kap),Math.ceil(8*ln(X))])run(X,n,R);
}
console.log({samples,cells,first,peak});

// Direct anchor for the normal/singular examples. No reliance on untested orbits.
assert.equal(T(5),8);assert.equal(T(85),128);
// Verify that the killed and un-killed phases respect balanced coalescence
// when a target has not been visited before the meeting.
let pairs=0,matched=0,skipped=0;
for(let x=16000;x<20000;x++)for(const q of [1,2,5,8,13,32,81]){
  let y=x,z=x+q,c=0,d=0,s=0,t=0;
  pairs++;
  for(let i=0;i<100;i++){
    if(y===z&&c===d){
      close(s-t,ln((x+q)/x));matched++;break;
    }
    if(y===5||z===5){skipped++;break}
    if(y%2){c++;s+=Math.log1p(1/(3*y))}
    if(z%2){d++;t+=Math.log1p(1/(3*z))}
    y=T(y);z=T(z);
  }
}
console.log({pairs,matched,skipped});
