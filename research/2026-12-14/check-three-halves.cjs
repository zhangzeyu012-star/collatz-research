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
const mismatch=log2(quot(one,mul(C(4),mul(p,q))));
greater(alpha,C(488,1000));greater(C(489,1000),alpha);
greater(p,C(6309,10000));greater(mismatch,C(1024,10000));
greater(sigma,C(94995552,10**8));greater(C(94995553,10**8),sigma);
const eta=C(1,1e6),delta=C(135,1e5),v=C(278,1e5),u=C(113,1e4),h=C(4708,1e4);
greater(v,quot(delta,alpha));
greater(u,quot(add(delta,mul(add(one,alpha),add(v,eta))),alpha));
greater(sub(sub(sub(mul(sigma,C(1,2)),delta),v),mul(add(one,alpha),eta)),h);
greater(C(18,1e4),quot(add(v,eta),lambda));
greater(sub(C(1,4),mul(log(C(2)),sub(C(1,2),h))),C(229,1000));
greater(C(196,1e4),add(add(mul(C(2),delta),mul(add(one,alpha),u)),mul(add(one,mul(C(2),alpha)),eta)));
const b=sub(mul(C(1309,1e4),C(229,1000)),C(18,1e4));
greater(quot(C(2),log(C(2))),C(288,100));
greater(add(mul(C(512,1e4),C(229,1000)),quot(mul(C(288,100),mul(b,b)),C(272,1000))),C(201,1e4));
console.log({sigma:sigma.map(String),alpha:alpha.map(String),denominator:String(D)});

function read(x,l) {
  let word=0,s=0,offset=0,lowest=x;
  for(let i=0;i<l;i++) {
    if(x%2){word+=2**i;s++;offset=3*offset+2**i;x=(3*x+1)/2;}
    else x/=2;
    lowest=Math.min(lowest,x);
  }
  return {x,lowest,s,word,offset};
}
const get=(m,k,make)=>{if(!m.has(k))m.set(k,make());return m.get(k);};
const incr=(m,k,w)=>m.set(k,(m.get(k)||0)+w);
const H=m=>[...m.values()].reduce((s,x)=>s-x*Math.log2(x),0);
const bits=x=>x===0||x===1?0:-x*Math.log2(x)-(1-x)*Math.log2(1-x);
const pp=1/Math.log2(3);
let groupsChecked=0,pointCount=0,pairs=0,collisions=0,flips=0,checks=0;
for(let L=6;L<=16;L++) {
  const m=Math.floor(L/2),n=L-m,X=2**L,groups=new Map();
  // Deliberately use a lower barrier in these finite tests.
  for(let x=X/2;x<2*X;x++){
    const B=read(x,n),P=read(B.x,m),F=read(P.x,n);
    if(Math.min(B.lowest,P.lowest,F.lowest)<X/2)continue;
    const group=get(groups,[B.s,P.s,F.s].join('/'),()=>[]);
    group.push({x,B,P,F});pointCount++;
  }
  for(const group of groups.values()) {
    const buckets=new Map(),bc=new Map(),bfc=new Map(),ww=new Map(),wf=new Map(),wf2=new Map();
    const align=new Map();
    let mean=0;
    for(const t of group){
      get(buckets,t.B.word,()=>[]).push(t);
      incr(bc,t.B.word,1/group.length);
      incr(bfc,[t.B.word,t.F.word].join('/'),1/group.length);
    }
    for(const bucket of buckets.values())for(const x of bucket)for(const y of bucket){
      pairs++;
      const k=(y.x-x.x)/2**n;
      assert(Number.isInteger(k));assert.equal(y.B.x-x.B.x,3**x.B.s*k);
      const A=3**(x.B.s+x.P.s)*k,Q=2**m*(y.P.x-x.P.x);
      assert(Number.isSafeInteger(A));assert.equal(A-Q,x.P.offset-y.P.offset);
      if(x.F.word===y.F.word && k!==0){assert(Q%X===0);collisions++;}
      const prob=1/(group.length*bucket.length);
      const w=[x.P.word,y.P.word,k].join('/');
      incr(ww,w,prob);incr(wf,w+'/'+x.F.word,prob);incr(wf2,w+'/'+y.F.word,prob);
      for(let i=0;i<n;i++){
        const key=[w,i,x.F.word%2**i].join('/');
        const key2=[w,i,y.F.word%2**i].join('/');
        const diff=((x.F.word^y.F.word)>>i)&1;
        assert.equal(get(align,key,()=>key2+'/'+diff),key2+'/'+diff);
        mean+=prob*diff;flips+=diff;checks++;
      }
    }
    const d=group[0].F.s;
    const cross=-d*Math.log2(pp)-(n-d)*Math.log2(1-pp);
    const cond=H(bfc)-H(bc),J=cross+H(ww)-(H(wf)+H(wf2))/2;
    assert(mean>=n/2-Math.log(2)*(n-cond)-1e-8);
    const qbar=Math.min(1,Math.max(0,(d-mean/2)/(n-mean)));
    assert(J>=cross-mean-(n-mean)*bits(qbar)-1e-8);
    groupsChecked++;
  }
}
console.log({groupsChecked,pointCount,pairs,collisions,checks,flips});
// Seven samples. Check constants by interval arithmetic, without any finite-L claims.
const v7=C(493,1e5),d7=C(24,1e4),h7=C(4676,1e4),rho=C(4549,1e4);
greater(v7,quot(d7,alpha));
greater(sub(sub(sub(mul(sigma,C(1,2)),d7),v7),mul(add(one,alpha),eta)),h7);
greater(sub(sub(mul(C(2),p),one),quot(mul(C(4),add(v7,eta)),lambda)),C(249,1000));
greater(sub(C(1,2),mul(log(C(2)),sub(one,mul(C(2),h7)))),rho);
greater(C(205,100),quot(one,alpha));
greater(C(20),add(add(one,mul(C(7),alpha)),mul(add(C(6),quot(one,alpha)),add(one,alpha))));
const lower7=sub(sub(sub(mul(sigma,C(1,2)),mul(C(1505,100),d7)),mul(C(8562,1000),v7)),C(2,1e5));
greater(lower7,C(396,1000));
const q2=C(281,1000);
greater(quot(mul(C(249,1000),C(249,1000)),sub(one,mul(C(12,7),rho))),q2);
greater(C(694,1000),log(C(2)));
greater(C(395,1000),mul(C(1,2),sub(one,quot(add(mul(q2,C(1,2)),mul(mul(q2,q2),C(1,12))),C(694,1000)))));
// All 7-tuples for nontrivial buckets of size <= 4 in the test range.
let buckets7=0,tuples7=0,evaluations=0;
for(let L=6;L<=10;L++){
  const m=Math.floor(L/2),n=L-m,X=2**L,buckets=new Map();
  for(let x=X/2;x<2*X;x++) {
    const B=read(x,n),P=read(B.x,m),F=read(P.x,n);
    if(Math.min(B.lowest,P.lowest,F.lowest)<X/2)continue;
    get(buckets,[B.word,P.s,F.s].join('/'),()=>[]).push(F.word);
  }
  for(const row of buckets.values()){
    const t=row.length;
    if(t<2||t>4)continue;
    buckets7++;
    for(let i=0;i<n;i++){
      const signs=row.map(w=>2*((w>>i)&1)-1);
      let ss=0,ys=0,dd=0;
      for(const a of signs)for(const b of signs)dd+=Number(a!==b);
      for(let j=0;j<t**7;j++){
        let y1=signs[j%t],e=0;
        for(let a=0,k=j;a<7;a++,k=Math.floor(k/t))e+=y1*signs[k%t];
        ss+=e*e;ys+=e*y1;evaluations++;
      }
      assert.equal(ss,49*t**7-84*dd*t**5);
      assert.equal(ys,7*t**6*signs.reduce((a,b)=>a+b,0));
    }
    tuples7+=t**7;
  }
}
console.log({buckets7,tuples7,evaluations});
