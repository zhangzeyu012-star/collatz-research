// node check-clock-angle.cjs
// Real T trajectories. Piecewise constant densities integrated in double precision.
'use strict';
const assert = require('node:assert/strict');
const a=Math.log(2), b=Math.log(3);
const T=x=>{assert.ok(Number.isSafeInteger(x)&&x>0);return x%2?(3*x+1)/2:x/2};
const near=(x,y)=>assert.ok(Math.abs(x-y)<2e-8,[x,y].join(' vs '));
const mod=x=>x-Math.floor(x);
const sum=v=>v.reduce((x,y)=>x+y,0);
const L1=(v,w)=>v.reduce((s,z,i)=>s+Math.abs(z-w[i]),0);
let labels=0,swaps=0,bins=0,relations=0;
function arrival(y){
  const memo=new Map([[1,-1],[y,0]]);
  return function H(x){
    const chain=[];
    while(!memo.has(x)){
      assert.ok(chain.length<10000);
      chain.push(x);x=T(x);
    }
    let h=memo.get(x);
    while(chain.length)memo.set(chain.pop(),h=h<0?-1:h+1);
    return h;
  };
}
const H1=arrival(1),H5=arrival(5),H85=arrival(85);
function profile(N,H,factor){
  const s=Math.log(N), K=Math.ceil(b*N**factor), w=1/K;
  const events=[],p=[], temporal=new Array(K).fill(0), sparse=[];
  let runs=0, active=new Set(), last=0, used=0, cont=0, variation=0, length=0;
  // All arc coordinates normalized to one turn. Build intervals for equal first times.
  let from=N;
  function arc(h,l,r){
    if(r<=l)return;
    assert.ok(l>=0&&r<=1);
    if(!sparse[h])sparse[h]=new Map();
    events.push([l,h,1],[r,h,-1]);p[h]=(p[h]||0)+r-l;
    for(let i=Math.floor(K*l);i<Math.min(K,Math.ceil(r*K));i++){
      const e=Math.min(r,(i+1)/K)-Math.max(l,i/K);
      if(e<=0)continue;
      const row=sparse[h];
      row.set(i,(row.get(i)||0)+e);temporal[i]+=e;bins++;
    }
  }
  for(let x=N;x<=3*N;x++){
    if(x!==3*N&&H(x)===H(from))continue;
    const h=H(from);
    if(h>=0){
      const l=mod((Math.log(from)-h*a)/b), len=Math.log(x/from)/b;
      length+=len;runs++;
      arc(h,l,Math.min(1,l+len));
      if(l+len>1)arc(h,0,l+len-1);
    }
    from=x;
  }
  for(let h=0;h<p.length;h++)p[h]??=0;
  const d=sum(p);
  near(d,length);near(sum(temporal),d);
  assert.ok(d>0);
  // q_h(u) is binary. The continuous conditional law is uniform on active h.
  let blockEdges=0;
  events.sort((x,y)=>x[0]-y[0]||x[2]-y[2]);
  for(const [u,h,dir] of events){
    if(u-last>1e-12&&active.size){
      const size=active.size;
      used+=u-last;variation+=blockEdges*(u-last);
      let overlap=0;
      for(const j of active)overlap+=Math.min(1/size,p[j]/d);
      cont+=2*(1-overlap)*size*(u-last)/d;
    }
    // Tiny endpoint roundoff is handled via the run construction (no touching
    // cells of the same time in the finite samples used here).
    if(dir>0)assert.ok(!active.has(h));else assert.ok(active.has(h));
    blockEdges+=dir*(2-2*Number(active.has(h-1))-2*Number(active.has(h+1)));
    if(dir>0)active.add(h);else active.delete(h);
    last=u;swaps++;
  }
  assert.equal(active.size,0);assert.equal(blockEdges,0);
  assert.ok(2*used<=variation+1e-8);
  let common=0,cellLoss=0;
  for(let h=0;h<p.length;h++){
    if(!sparse[h])continue;
    for(const [i,v] of sparse[h]){
      assert.ok(v<=w+1e-12);common+=Math.min(v/d,p[h]*temporal[i]/(d*d));
      cellLoss+=2*v*(1-v/w);
    }
  }
  const dep=2*(1-common);
  assert.ok(dep<=cont+1e-7&&cont-dep<=2*cellLoss/d+1e-7);
  // Test the sorted-cell upper bound for 4 proportions of the cells.
  temporal.sort((x,y)=>y-x);
  for(const z of [.01,.05,.125,.5]){
    const k=Math.ceil(K*z);
    assert.ok(sum(temporal.slice(0,k))<=sum(p.map(x=>Math.min(k/K,x)))+1e-8);
  }
  return {d,used,cont,dep,p,variation,runs};
}
for(const exp of [8,11,14,17]){
  const N=2**exp;
  for(let x=N;x<3*N;x++){
    const j=H1(x),k=H5(x),l=H85(x);
    assert.ok(j>=0 && (k<0||l<0));
    if(k>=0){assert.equal(k+H1(5),j);relations++;}
    if(l>=0){assert.equal(l+H1(85),j);relations++;}
    labels++;
  }
  for(const [y,H] of [[1,H1],[5,H5],[85,H85]]){
    const A=profile(N,H,1), B=profile(N,H,.5);
    near(A.cont,B.cont);near(A.d,B.d);
    let shift=[0,...A.p], orig=[...A.p,0];
    assert.ok(L1(shift,orig)<=A.variation+1e-8);
    const values=[A.d,A.used,Math.sqrt(Math.log(N))*A.used,A.cont,A.dep,B.dep];
    console.log(N,y,...values.map(x=>x.toFixed(6)));
  }
}
console.log({labels,relations,swaps,bins});
