"use strict";
// node check-landing-tails.cjs
const assert=require("node:assert/strict");
const T=x=>{
  const v=(x%2 ? 3*x+1 : x);
  assert(Number.isSafeInteger(v));
  return v/2;
};
const nextOdd=z=>{do z=T(z);while(!(z%2));return z;};
function build(F,depth) {
  // s_j = ceil(j log_2 3)+1, computed by exact comparisons.
  const starts=[];
  let s=0, A=1n, D=1n, Z=0n;
  for(let j=1;j<=depth;j++){
    let a=1;
    while((D<<BigInt(a))<=6n*A) a++;
    Z=(Z<<BigInt(a))+A; A*=3n;
    D<<=BigInt(a); s+=a;
    assert(D>2n*A && D<4n*A);
    starts.push({s,A,D,Z});
  }
  let residue=0n;
  for(let q=3n;q<=A;q*=3n){
    while((residue*D-Z)%q) residue+=q/3n;
    assert(residue<q);
  }
  if(residue%2n===0n) residue+=A;
  const y=Number(residue+2n*A*((BigInt(F)-residue)/(2n*A)));
  assert(y>0.8*F);
  let u=y;
  const seen=new Set();
  for(const row of starts){
    const v=BigInt(y)*row.D-row.Z;
    assert.equal(v%row.A,0n);
    let x=Number(v/row.A);
    assert(x%2===1 && F<x && x<4*F && !seen.has(x));
    seen.add(x);
    assert.equal(nextOdd(x),u);
    u=x;
    for(let k=0;k<row.s;k++){
      assert(x>F); x=T(x);
    }
    assert.equal(x,y);
  }
  const units=[...seen].filter(x=>x%3!==0);
  assert(units.length>=depth-1);
  return {y,units:units.length};
}
function histogram(F,H){
  const counts=new Uint32Array(F+1);
  let missing=0;
  for(let n=H+1;n<=2*H;n++){
    let x=n;
    for(let j=0;x>F && j<4096;j++) x=T(x);
    if(x>F){missing++;continue;}
    assert(x>F/2);
    counts[x]++;
  }
  return {counts,missing};
}
function shortWords(F,depth){
  let checks=0;
  for(let z=F+1;z<=8*F;z+=2){
    let x=z,j=0,D=1n,A=1n,Z=0n;
    while(x>F && j<=depth){
      if(x%2){Z=3n*Z+D;A*=3n;j++;}
      D*=2n;
      x=T(x);
    }
    if(x>F || j>depth)continue;
    assert(BigInt(x)*D===A*BigInt(z)+Z);
    assert(A<D);
    assert(3n*Z<=BigInt(j)*D);
    checks++;
  }
  return checks;
}
for(const [F,b] of [[4096,5],[16384,6],[65536,7],[262144,8]]){
  const {y,units}=build(F,b);
  const first=histogram(F,F), second=histogram(F,2*F);
  const h=histogram(F,8*F);
  assert(first.counts[y]+second.counts[y]>=units);
  let largest=0, target=0;
  h.counts.forEach((n,i)=>{if(n>largest){largest=n;target=i;}});
  console.log({F,b,y,units,shortWords:shortWords(F,16),
    sameTarget:first.counts[y]+second.counts[y],at8F:h.counts[y],
    maxAt8F:largest,target,missing:first.missing+second.missing+h.missing});
}
for (let b of [12,18,24]) {
  const F=20*3**b;
  console.log({F,b,...build(F,b)});
}
