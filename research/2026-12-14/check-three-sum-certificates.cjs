'use strict';
const assert = require('node:assert/strict');
const T = x => x%2 ? (3*x+1)/2 : x/2;
// Sample shortcut heights and count representations by three elements
// outside the component of 1. All additions below are ordered.
const cap=2**20, maxN=2**14;
const head=new Int32Array(cap+1),size=new Int32Array(cap+1);
function root(x) {
  while(x!==head[x]) { head[x]=head[head[x]];x=head[x] }
  return x;
}
function join(x,y){
  x=root(x);y=root(y);
  if(x===y)return;
  if(size[x]<size[y])[x,y]=[y,x];
  head[y]=x;size[x]+=size[y];
}
// Coefficients count at most N^2 ordered triples per target (two free indices).
// Use base 2^32, then recover one coefficient exactly by a hex slice.
assert(maxN**2 < 2**32);
function cube(b){
  const P=BigInt('0x'+Array.from(b).reverse().map(bit=>bit?'00000001':'00000000').join(''));
  const h=(P**3n).toString(16).padStart(8*b.length,'0');
  return n=>parseInt(h.slice(h.length-8*(n+1),h.length-8*n),16);
}
let checked=0;
const previous=new Map();
for(let H=1;H<=cap;H++){
  head[H]=H;size[H]=1;
  if(H%2===0)join(H,H/2);
  if(H%3===2)join(H,(2*H-1)/3);
  if(H<64||(H&(H-1))!==0)continue;
  const k=Math.min(maxN,H),b=new Uint8Array(k+1);
  for(let x=1;x<=k;x++)b[x]=Number(root(x)!==root(1));
  const coeff=cube(b);
  const B=[];
  for(let x=1;x<=k;x++)if(b[x])B.push(x);
  if(H<=1024){
    const pairs=new Int32Array(k+1),triples=new Int32Array(k+1);
    for(const x of B)for(const y of B)if(x+y<=k)pairs[x+y]++;
    for(const x of B)for(let z=1;z+x<=k;z++)triples[x+z]+=pairs[z];
    for(let n=1;n<=k;n++){assert.equal(coeff(n),triples[n]);checked++}
  }
  let gap=0,gaps=0;
  for(let n=1;n<=k;n++){
    const count=coeff(n);
    assert(count<=(previous.get(n)??Infinity));previous.set(n,count);
    if(!count){gap=n;gaps++}
  }
  const left=B.filter(x=>x<=gap).length;
  console.log({H,k,unknown:B.length,triplesAtK:coeff(k),gaps,gap,left});
}
console.log({checked});
