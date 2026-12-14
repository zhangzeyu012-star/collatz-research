// node check-real-boundary.cjs
// Exact finite identities used by the argument. No infinite coding claims here.
'use strict';
const assert=require('node:assert/strict');
const T=x=>x%2?(3*x+1)/2:x/2;
const step=(x,j)=>{let P=0,R=0;
  for(let i=0;i<j;i++){let e=x%2;P+=e;R=e?(3*R+1)/2:R/2;x=T(x);}
  return {x,P,R};
};
let tests=0,zero=0,compressed=0,hits=0;
const m=4,H=3,K=1,M=3**H*2**(3*m);
for(let r=0;r<M;r++){
  const V=r+2*M;
  const v=step(V,m);
  const reps=new Map();
  for(let h=0;h<=H;h++)for(let k=-K;k<=K;k++){
    const c=V%3**h,Y=Math.floor(V/3**h)+k;
    const y=step(Y,m),l=h+v.P-y.P;
    assert.equal((3**h*k-c)*3**y.P + 3**y.P*V + 3**h*2**m*y.R,3**h*2**m*y.x);
    const rep=l+','+y.x;
    if(reps.has(rep)){
      compressed++;
      const [hh,YY]=reps.get(rep);
      const prev=step(YY,3*m),cur=step(Y,3*m);
      assert.equal(hh-prev.P,h-cur.P);assert.equal(prev.x,cur.x);
    }else reps.set(rep,[h,Y]);
    let x1=V,x2=Y,L=h,R1=0,R2=0,p=0,met=false;
    for(let i=0;i<=3*m;i++){
      tests++;
      if(!L){
        zero++;
        assert.equal(x2-x1,(3**h*k-c)*3**p/2**i+R2-R1);
        if(x1===x2)met=true;
      }
      if(met){assert.equal(x1,x2);assert.equal(L,0);}
      const e=x1%2,f=x2%2;
      L+=e-f;p+=e;R1=e?(3*R1+1)/2:R1/2;R2=f?(3*R2+1)/2:R2/2;
      x1=T(x1);x2=T(x2);
    }
    if(met)hits++;
  }
}
// The aligned U identity is tested by taking two roots at different points
// of the very same finite path. Use exp(U)=2^-j 3^B X_j at a finite cut.
let aligned=0,events=0;
for(let x=1;x<=25000;x++){
  const N=24,u=5,deep=step(x,N),shallow=step(x,N-u);
  const v=shallow.P-deep.P;
  assert.equal(step(shallow.x,u).x,deep.x);
  assert.equal(step(shallow.x,u).P,0-v);
  for(let j=0;j<=N-u;j++){
    const a=step(x,N-u-j);
    const Bx=deep.P-a.P, By=shallow.P-a.P;
    assert.equal(By-Bx-v,0);
    const Xcorr=x*3**deep.P/2**N * 2**(j+u)/3**Bx;
    const Ycorr=x*3**shallow.P/2**(N-u) * 2**j/3**By;
    // The two corrected real coordinates are compared in double precision.
    assert.ok(Math.abs(Xcorr-Ycorr)<1e-12*Math.max(1,a.x));
    assert.ok(Math.abs(Xcorr+a.R-a.x)<1e-12*Math.max(1,a.x));
    aligned++;
  }
  if(deep.x===1&&shallow.x===1)events++;
}
console.log({M,tests,zero,compressed,hits,aligned,events});
