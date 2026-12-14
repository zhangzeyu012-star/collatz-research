'use strict';
const assert=require('node:assert/strict');
const T=x=>x%2?(3*x+1)/2:x/2;
const ln=Math.log, kappa=ln(2)-ln(3)/2;

// Check the simultaneous-time restriction for moving periodic and
// nonperiodic targets. Here z is only used if the tail after l(z)
// cannot yet have entered {1,2}. For this bounded verification we
// inspect first arrivals at times after l(z) and stop at repetition.
let checks=0, periodic=0, kept=0;
for(let z=8;z<=2**17;z++){
  let B=Math.ceil(z/3),j=3*B-z,l=Math.floor(Math.log2(z)/2);
  let x=z,y=B,delta=1;
  const seenX=new Set(),seenY=new Set();
  for(let t=0;t<l;t++){
    seenX.add(x);seenY.add(y);
    delta+=x%2-y%2;
    x=T(x);y=T(y);
  }
  if(x!==y||delta!==0||x<=2)continue;
  const tail=new Set();
  for(let w=x;!tail.has(w);w=T(w)){
    assert(3*w+1<Number.MAX_SAFE_INTEGER);
    tail.add(w);
  }
  // Certify this finite trajectory's eventual cycle independently.
  assert(tail.has(1)&&tail.has(2));kept++;
  for(const w of tail){
    assert(!seenX.has(w)&&!seenY.has(w));
    if(w<=2)periodic++;
    checks++;
  }
  assert((4-j)*z*z>=(j*j+4*j)*z+2*j*j);
}
console.log({kept,checks,periodic});

function histogram(N,k,W){
  const stats=new Map();
  for(let b=N;b<3*N;b+=W){
    const counts=new Map();
    for(let x=b;x<Math.min(b+W,3*N);x++){
      let y=x;
      for(let t=0;t<k && y>2;t++){
        assert(3*y+1<Number.MAX_SAFE_INTEGER);
        y=T(y);
      }
      if(y>2)counts.set(y,1+(counts.get(y)||0));
    }
    for(const [y,c] of counts){
      if(!stats.has(y))stats.set(y,{n:0,e:0,a:[],y});
      const o=stats.get(y);
      o.n+=c;o.e+=c*c;o.a.push(c);
    }
  }
  let max={n:0},peak=0;
  for(const o of stats.values()){
    assert(o.e<=o.n*W&&o.n*o.n<=o.e*o.a.length);
    peak=Math.max(peak,o.e/W);
    if(o.n>max.n)max=o;
  }
  const a=max.a.sort((x,y)=>y-x);
  let half=0,total=0;
  while(2*total<max.n)total+=a[half++];
  const H=a.reduce((s,c)=>s-(c/max.n)*ln(c/max.n),0);
  assert(H>=ln(max.n/W)-1e-10 && H<=ln(a.length)+1e-10);
  console.log(N,k,W,max.y,max.n,peak,half,a.length,a[0],a.filter(c=>10*c>=W).length,+H.toFixed(6));
}
console.log('N k W y M P halfBlocks nonemptyBlocks maxInBlock atLeast10Percent entropy');
for(const n of [12,16,18]){
  const N=2**n;
  for(const k of [Math.floor(ln(N)/kappa),Math.ceil(8*ln(N))]) histogram(N,k,2**(n/2));
}

// Empirical correction law for first visits to 4. It is an unconditional
// subprobability distribution before dividing by the measured count.
const N=2**18,data=[];
for(let x=N;x<3*N;x++){
  let y=x,a=0;
  for(let i=0;i<600 && y!==4;i++){
    if(y%2)a+=Math.log1p(1/(3*y));
    assert(3*y+1<Number.MAX_SAFE_INTEGER);y=T(y);
  }
  if(y===4)data.push(a);
}
console.log('samples',data.length,'of',2*N);
console.log('bits halfCover entropy predictedMainTerm normalizedPowerSum');
for(const j of [6,8,10,12,14,16]){
  const m=new Map(),r=2**(-j),h=ln(1/r);
  for(const a of data){
    const bin=Math.floor(a/r);m.set(bin,1+(m.get(bin)||0));
  }
  const p=Array.from(m.values(),x=>x/data.length).sort((a,b)=>b-a);
  let i=0,v=0;
  while(v<.5)v+=p[i++];
  const H=-p.reduce((s,x)=>s+x*ln(x),0);
  const Z=p.reduce((s,x)=>s+x**1.02,0)/(r*Math.sqrt(h))**.02;
  console.log(j,i,+H.toFixed(6),+(h-.5*ln(h)).toFixed(6),+Z.toFixed(6));
}
// Check that a loss after shifting an input in an exact-time peak
// must be accounted for by failure of fusion, early arrival or an edge.
const k=Math.ceil(8*ln(N)),peak=[];
function trace(x,n){
  let odd=0,y=x,first=Infinity;
  for(let i=0;i<=n;i++){
    if(y===4 && first===Infinity) first=i;
    if(i===n)break;
    assert(3*y+1<Number.MAX_SAFE_INTEGER);
    odd+=y%2;y=T(y);
  }
  return {y,odd,first};
}
for(let x=N;x<3*N;x++)if(trace(x,k).first===k)peak.push(x);
const set=new Set(peak);
assert.equal(peak.length,6808);
for(const d of [1,7,16,31]){
  let lost=0,fail=0,edge=0,early=0;
  const l=16;
  for(const x of peak){
    const a=trace(x,l),b=trace(x+d,l),f=b.odd!==a.odd||a.y!==b.y;
    if(f)fail++;
    if(!set.has(x+d)){
      lost++;
      if(x+d>=3*N)edge++;
      else if(b.first<=l)early++;
      else assert(f);
    }
  }
  assert(lost<=fail+edge+early);
  console.log({d,l,lost,fail,edge,early});
}
