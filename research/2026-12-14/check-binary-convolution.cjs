'use strict';
const assert=require('node:assert/strict');
// Fixed point intervals. Every elementary operation rounds outwards.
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
// For 1 <= x <= 3, log x = 2 sum_{j>=0} t^(2j+1)/(2j+1), t=(x-1)/(x+1).
// After 80 terms tail <= 2*(1/2)^161/(161*(1-1/4)) < 1/D.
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
// Variable split, using the same interval arithmetic as check-three-halves.cjs.
const beta=C(109,1000),zeta=C(1565,10000),rho=C(1506568,1e7);
const B=sub(one,beta),Z=sub(one,zeta),rho2=mul(rho,rho);
greater(mul(beta,zeta),mul(mul(B,Z),rho2));
const a=mul(C(1,2),log2(quot(add(one,rho),sub(one,rho))));
const twoPa=mul(mul(C(2),p),a);
const K=sub(sub(twoPa,a),mul(C(1,2),log2(quot(one,sub(one,rho2)))));
const c=mul(C(1,2),sub(add(beta,zeta),K));
function tangent(r,w){
  const l=log2(quot(r,sub(one,r)));
  return [mul(w,sub(log2(quot(one,sub(one,r))),mul(p,l))),mul(w,mul(p,l))];
}
const [I1,A1]=tangent(C(649727,1e6),B),[I2,A2]=tangent(C(630957,1e6),Z);
const diff=mul(C(1,2),sub(I1,I2)),E=add(mul(C(1,2),add(I1,I2)),c);
const cu=add(sub(sub(A2,A1),diff),c),cv=sub(add(add(diff,c),twoPa),A2);
const ch=sub(add(add(mul(C(2),c),twoPa),beta),add(cu,cv));
greater(C(0),cu);greater(C(0),cv);greater(C(611,1000),ch);
greater(C(93669854,1e8),E);greater(E,C(93669853,1e8));
greater(E,sub(sigma,mul(alpha,C(3,100))));
greater(add(E,mul(C(611,1000),C(11,100))),one);
greater(C(9367,1e4),add(E,C(1111,1e9)));
for(const [key,v] of Object.entries({E,cu,cv,ch,K}))console.log(key,v.map(x=>Number(x)/1e32));

// Small samples only. H=1. Exact integers until the floating kernel comparison.
const step=x=>x%2?(3*x+1)/2:x/2;
const mod=(x,M)=>(x%M+M)%M;
function inverse(a,M){let t=1;while((t*a)%M!==1)t+=2;return t;}
const stats={x:0,groups:0,dPairs:0,aPairs:0,kernels:0,products:0,skipped:0};
const js=new Set();
for(let L=10;L<=16;L++){
  const N=2**L,groups=new Map();
  for(let x=N/2;x<2*N;x++){
    let y=x,low=x;
    const path=[x],ones=[0];
    for(let i=0;i<2*L;i++){
      ones.push(ones[i]+y%2);y=step(y);low=Math.min(low,y);path.push(y);
    }
    if(low<N/2)continue;
    const t=ones[L];
    let n=0;while(2**n*3**ones[n]<3**t)n++;
    const b=ones[n],m=L-n,f=t-b;
    let R=0;while(2**(R+n)<2*3**t)R++;
    if(R>L){assert(t*Math.log2(3)>1.03*L);stats.skipped++;continue;}
    assert(n>0&&m>0&&R>0&&R<=L);
    const M=2**m,J=2**n,W=2**R,z=path[n],Y=path[L],d=ones[L+R]-t;
    const xb=x%J,zb=z-3**b*Math.floor(x/J),zp=z%M,cp=M*Y-3**f*z;
    const inv=inverse(3**b,M),aB=mod(-inv*zb,M),cP=mod(inv*zp,M);
    const j=(Math.floor(x/J)-aB-cP)/M;
    const A=3**f*(zb+3**b*aB)/M,Dp=(3**t*cP+cp)/M;
    assert(Number.isInteger(j)&&j>=-1&&j<=1);js.add(j);
    assert(Number.isSafeInteger(A)&&Number.isSafeInteger(Dp));
    assert.equal(Y,A+Dp+3**t*j);
    const key=[n,b,f,d].join('/');
    if(!groups.has(key))groups.set(key,{W,R,t,d,M,F:new Map(),G:new Map(),count:[0,0,0]});
    const {F,G,count}=groups.get(key);
    if(F.has(xb))assert.equal(F.get(xb),A%W);
    if(G.has(zp))assert.deepEqual(G.get(zp),[Dp,cP,cp]);
    F.set(xb,A%W);G.set(zp,[Dp,cP,cp]);count[j+1]++;stats.x++;
  }
  for(const {W,R,t,d,M,F,G,count} of groups.values()){
    stats.groups++;
    const left=new Map(),right=new Map(),fibres=new Map();
    for(const u of F.values()){stats.aPairs+=left.get(u)||0;left.set(u,(left.get(u)||0)+1);}
    for(const [v,k,h] of G.values()){
      const w=v%W;
      right.set(w,(right.get(w)||0)+1);
      if(!fibres.has(w))fibres.set(w,[]);
      const fibre=fibres.get(w);
      for(const [v0,k0,h0] of fibre){
        const A=3**t*(k-k0),Q=M*(v-v0);
        assert(A!==0&&Q%(M*W)===0&&A-Q===h0-h&&A!==Q);
        stats.dPairs++;
      }
      fibre.push([v,k,h]);
    }
    if(L>13)continue;
    const norm=(tab,b)=>[...tab.values()].reduce((s,v)=>s+v**(1/(1-b)),0)**(1-b);
    const bound=W**(.109+.1565)*norm(left,.109)*norm(right,.1565),r=.1506568;
    for(let j=-1;j<=1;j++){
      let total=0;
      for(const [u,l] of left)for(const [v,h] of right){
        let y=mod(u+v+j*3**t,W),w=1;
        for(let i=0;i<R;i++){w*=y%2?1+r:1-r;y=step(y);}
        total+=l*h*w;stats.products++;
      }
      assert(total<=bound*(1+1e-10));
      assert(count[j+1]*(1+r)**d*(1-r)**(R-d)<=total*(1+1e-10));
      stats.kernels++;
    }
  }
}
console.log(stats,[...js]);

// Section 8. At theta=1/2, v=3p-1. Scale the small probability by 8.
const vhalf=sub(mul(C(3),p),one),small=sub(one,vhalf);
const entropyV=add(mul(vhalf,log2(quot(one,vhalf))),
  mul(small,add(C(3),log2(quot(one,mul(C(8),small))))));
const lower=mul(C(1,2),add(sigma,entropyV));
greater(lower,C(72070023,1e8));greater(C(72070024,1e8),lower);
greater(mul(g,sub(p,q)),sub(one,sigma));
const test={constructed:0,returned:0,afterWindow:0};
for(let L=10;L<=20;L++){
  const n=Math.ceil(L/2),m=L-n,b=Math.ceil(n/Math.log2(3)),f=Math.ceil(.91*m);
  const V=(b+f)*Math.log2(3)-L;
  if(V<=(2-Math.log2(3))*n)continue;
  for(let x=2**L;x<2**(L+1);x++){
    let y=x,k=0,ok=true;
    for(let i=1;i<=L;i++){
      k+=y%2;y=step(y);
      if(3**k<2**(i<=n?i:i-n)){ok=false;break;}
      assert(y>x);
      if(i===n){if(k!==b){ok=false;break;}k=0;}
    }
    if(!ok||k!==f)continue;
    test.constructed++;
    let j=0,s=0;
    while(j<n&&y>x){s+=y%2;y=step(y);j++;}
    if(y<=x){assert(j-s*Math.log2(3)>=V-1e-12);test.returned++;}
    else{
      while(j<10*L&&y>x){y=step(y);j++;}
      if(y<x)test.afterWindow++;
    }
  }
}
console.log(test);
