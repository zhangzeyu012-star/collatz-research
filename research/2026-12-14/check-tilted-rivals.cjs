'use strict';
// Test the finite identities for the odd map, independently of the quotient graph.
const assert=require('node:assert/strict');
const pow3=[1n];for(let i=1;i<=10;i++)pow3.push(3n*pow3[i-1]);
const pow2=n=>1n<<BigInt(n);
const mod=(x,d)=>(x%d+d)%d;
function inverse(a,d){
  if(d===1n)return 0n;
  let u=1n,v=0n,b=d;
  while(b>0n){
    const q=a/b;[a,b]=[b,a-b*q];[u,v]=[v,u-v*q];
  }
  assert.equal(a,1n);return mod(u,d);
}
const words=[];
function add(cost,C,A){
  const k=cost.length,d=pow3[k];
  words.push({cost,C,A,k,d,y:mod(C*inverse(pow2(A),d),d)});
  if(k===5)return;
  for(let a=1;a<=5&&A+a<=11;a++)add(cost.concat(a),3n*C+pow2(A),A+a);
}
add([],0n,0);
let pairs=0,classes=0,samples=0,extensions=0,groups=0;
const seen=new Map();
for(const w of words){
  const key=[w.k,w.A,w.y].join('/');
  if(!seen.has(key))seen.set(key,[]);
  seen.get(key).push(w.C);
}
for(const list of seen.values()){
  list.sort((x,y)=>x<y?-1:x>y?1:0);
  for(let i=1;i<list.length;i++)assert(list[i]>list[i-1]);
  groups++;
}
for(const w of words.filter((_,i)=>i%11===0))for(const v of words){
  const m=pow3[Math.min(w.k,v.k)];
  const allowed=(w.y-v.y)%m===0n;
  const denom=pow3[Math.max(0,v.k-w.k)];
  let count=0n;
  for(let x=0n;x<denom;x++){
    // P_w(x) at the required 3-adic precision.
    const y=mod((w.d*x+w.C)*inverse(pow2(w.A),v.d),v.d);
    let z=y,ok=true;
    for(const a of v.cost.slice().reverse()){
      z=z*pow2(a)-1n;
      if(z%3n!==0n){ok=false;break}
      z/=3n;
    }
    assert.equal(ok,y===v.y);samples++;
    if(!ok)continue;
    count++;
    // Append the same letter to both paths; legality and slope ratio persist.
    const b=1+(w.A+v.A)%5;
    const y1=mod((3n*y+1n)*inverse(pow2(b),3n*v.d),3n*v.d);
    const z1=(y1*pow2(b)-1n)/3n;
    assert.equal(mod(z1,v.d),v.y);
    assert.equal(pow2(v.A+b)*w.d*3n*pow2(w.A)*v.d,
                 pow2(w.A+b)*v.d*3n*pow2(v.A)*w.d);
    extensions++;
  }
  assert.equal(count,allowed?1n:0n);
  if(v.k<w.k){
    let y=v.y;
    for(let j=w.k-v.k;j<w.k;j++){
      y=mod((3n*y+1n)*inverse(pow2(w.cost[j]),v.d),v.d);
    }
    assert.equal(allowed,y===v.y);classes++;
  }
  pairs++;
}
console.log({words:words.length,groups,pairs,classes,samples,extensions});
