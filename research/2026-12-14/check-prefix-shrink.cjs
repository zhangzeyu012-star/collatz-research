'use strict';
const assert=require('node:assert/strict');
const step=x=>x%2?(3*x+1)/2:x/2;
const lambda=Math.log2(3),p=1/lambda,mu=1-lambda/2;
// Strict entropy lower bounds by integer intervals. The printed decimals
// below are only for viewing.
const scale=10n**32n;
function ln(a,b){
  assert(a>=b&&a<=3n*b);
  let s=0n;
  for(let i=1n;i<=159n;i+=2n)s+=2n*scale*(a-b)**i/((a+b)**i*i);
  return [s,s+81n];
}
const l2=ln(2n,1n),l3=ln(3n,1n);
const hi=630929753572n,den=10n**12n;
assert(hi*l3[0]>den*l2[1]&&(hi-1n)*l3[1]<den*l2[0]);
function logLower(a,b){
  let r=0n;while(a>=2n*b){b*=2n;r+=scale;}
  return r+ln(a,b)[0]*scale/l2[1];
}
for(const [c,bound] of [[15,88565],[20,79193],[25,66378],[30,49144],[35,25024],[38,2492]]){
  const D=10n*den,V=D/2n+BigInt(c)*(hi-den/2n);
  const lo=V*logLower(D,V)+(D-V)*logLower(D,D-V);
  assert(100000n*lo>BigInt(bound)*D*scale);
  if(c===20)assert(lo*10n**8n>79193428n*D*scale);
}
for(let C of [1.5,2,2.5,3,3.5,3.8]){
  let v=.5+(p-.5)*C;
  console.log({C,v,H:-v*Math.log2(v)-(1-v)*Math.log2(1-v)});
}
let cols=0,states=0,pairs=0;
for(let n=1;n<=10;n++)for(let r=0;r<2**n;r++){
  let m=6,L=n+m,base=2**L+r,b=0,Y=base;
  for(let i=0;i<n;i++){b+=Y%2;Y=step(Y);}
  cols++;
  let tabs=new Map();
  for(let k=0;k<2**m;k++){
    let x=base+2**n*k;
    for(let j=0;j<n;j++)x=step(x);
    assert.equal(x,Y+3**b*k);
    const y=x;
    let d=0,h=0;
    for(let i=0;i<16;i++){
      assert(Number.isSafeInteger(x*2**i)&&Number.isSafeInteger(y*3**d));
      if(2**i>=3**d*2**h){
        const E=x*2**i-y*3**d;
        assert(E>=0 && 2*E<=i*2**i);
        const key=[i,h,x%16].join(',');
        if(tabs.has(key)){
          const [k0,w,t]=tabs.get(key);
          assert.equal(t,d);
          const P=3**(b+d)*(k-k0), Q=2**i*(x-w);
          assert(Number.isSafeInteger(P)&&Number.isSafeInteger(Q));
          assert.equal(Math.abs(Q)%(2**(i+4)),0);
          assert(2*Math.abs(P-Q)<=i*2**i);
          if(k-k0<16)assert.notEqual(P,Q);
          pairs++;
        }
        tabs.set(key,[k,x,d]);h++;states++;
      }
      d+=x%2;x=step(x);
    }
  }
}
console.log({cols,states,pairs});
for(let L of [12,16,20]){
  let high=0,quick=0;
  for(let x=2**L+1;x<2**(L+1);x+=2){
    let v=x,ok=true;
    for(let i=1;i<=2*L;i++){
      v=step(v);assert(Number.isSafeInteger(v));
      if(v<=x){ok=false;break;}
    }
    if(!ok)continue;
    high++;
    for(let i=2*L+1;i<2.5*L;i++){
      v=step(v);assert(Number.isSafeInteger(v));
      if(v<x){quick++;break;}
    }
  }
  console.log({L,high,quick});
}
