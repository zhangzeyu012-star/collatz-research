'use strict';
const assert=require('node:assert/strict');
const T=x=>x%2?(3*x+1)/2:x/2;
const max=2**22;
// First hit of 5 vs first hit of 1. The finite table uses only trajectories
// actually checked to a known value, never an assumption about unobserved ones.
const color=new Uint8Array(max+2);
color[1]=1;color[5]=2;
let maxVisit=0;
function get(x) {
  let y=x,n=0;
  while(!color[y]) {
    y=T(y);maxVisit=Math.max(maxVisit,y);
    assert(Number.isSafeInteger(y)&&++n<10000);
  }
  return color[y];
}
for(let i=1;i<color.length;i++)color[i]=get(i);
let mass=0,partial=0,block=0;
const selected=new Set([10,12,14,16,18,20,22]);
for(let x=1;x<=max;x++){
  if(x!==5)assert.equal(color[x],get(T(x)));
  mass+=color[x]-1;
  if(x>1&&color[x]!==color[x+1]){partial+=1/(x*Math.sqrt(Math.log(x)));block++}
  if((x&(x-1))===0){
    const k=Math.log2(x);
    if(selected.has(k))console.log(k,mass,block,partial.toFixed(8));
    block=0;
  }
}
assert.equal(color[5],2);assert.equal(color[85],1);
// Cost identities and the localization of the label error. Rational z=x+1/8.
// Check both signs of B_i-i/2, including intermediate positions on the lattice.
let paths=0,horizontal=0,diagonal=0,covered=0;
const val=(num,den)=>get(Number(num/den));
function edgeCount(num,den){
  let z=Number(num/den),c=0;
  for(const m of [z,2*z,3*z]){
    for(let j=m-8;j<=m+8;j++) c+=Number(get(j)!==get(j+1));
  }
  return c;
}
for(let n=2;n<=16;n+=2)for(let step=0;step<600;step++){
  const x=2**20+((step*123457+n*811)%2**19);
  let b=0,y=x,R=0n;
  for(let i=0;i<n;i++){
    if(y%2){b++;R=3n*R+2n**BigInt(i)}
    y=T(y);
  }
  const den=2n**BigInt(n);
  assert.equal(BigInt(y)*den,BigInt(x)*3n**BigInt(b)+R);
  const z=BigInt(8*x+1),D=8n*den;
  const A=z*3n**BigInt(b);
  assert.equal(get(y),color[x]);paths++;
  if(R<=40n*den&&3**b<2**n&&A/D>100n){
    const t=Number(A/D);
    assert(Math.abs(y-t)<=41);
    if(color[x]!==get(t)){
      assert(Array.from({length:99},(_,i)=>i+t-49).some(k=>get(k)!==get(k+1)));
    }
    covered++;
  }
  for(let k=Math.min(b,n/2);k<Math.max(b,n/2);k++){
    const a=z*3n**BigInt(k);
    if(a/D<=50n)continue;
    if(val(a,D)!==val(3n*a,D))assert(edgeCount(a,D)>0);
    horizontal++;
  }
  const a=z*3n**BigInt(n/2);
  if(val(a,D)!==val(3n*a,4n*D)){
    assert(edgeCount(a,D)+edgeCount(3n*a,4n*D)>0 ||
      get(Number(3n*a/(4n*D))*4)!==get(Number(a/D)*3));
    // Last comparison is within four places of 3*floor(a/D).
    assert(edgeCount(a,D)>0);
  }
  diagonal++;
}
console.log({maxVisit,paths,horizontal,diagonal,covered});
let ladders=0,bridges=0;
for(let m=32;m<65536;m++)for(const q of [1,3,5,7,11,33,99,517,65535,2*m-1]){
  let p=m,cost=0;
  for(let j=0;p%8!==4;j++){
    assert(j<7);
    cost+=(color[p]!==color[p+q])+(color[p+1]!==color[p+1+q]);
    p+=q;
  }
  assert.equal(T(T(T(p+1))),T(T(T(p))));
  assert.equal(color[p],color[p+1]);
  assert(cost>=Math.abs(color[m]-color[m+1]));
  ladders++;
  if(cost===1)bridges++;
}
console.log({ladders,bridges});
