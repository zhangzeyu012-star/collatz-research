'use strict';
const assert=require('node:assert/strict');
const h=12,n=1<<h;
const w=[];
for(let j=0;j<n;j++){
  let p=1n,x=j;
  for(let i=0;i<h;i++){
    p*=x%2?627n:373n;
    x=x%2?(3*x+1)/2:x/2;
  }
  w.push(p);
}
let total=0n;
for(let j=0;j<n;j++){
  let q=0n;
  for(let i=0;i<n;i++)q+=w[i]*w[(j-i)&(n-1)];
  total+=q*q;
}
const a=BigInt(n)*total,b=1000n**BigInt(4*h);
assert(a>=b&&a<3n*b);
const D=10n**32n;
function ln(a,b){
  assert(a>=b&&a<=3n*b);
  let s=0n;
  for(let i=1n;i<=159n;i+=2n)s+=2n*D*(a-b)**i/((a+b)**i*i);
  return [s,s+81n];
}
const l2=ln(2n,1n),l3=ln(3n,1n),ell=ln(1263n,1250n);
const mulDivUp=(a,b,c)=>(a*b+c-1n)/c;
const up=(a,b)=>mulDivUp(a,D,b),lo=(a,b)=>a*D/b;
const p=[lo(l2[0],l3[1]),up(l2[1],l3[0])];
function entropy(r){
  const g=ln(r,1000n-r),h=ln(1000n,1000n-r);
  return [lo(h[0],l2[1])-up(g[1],l3[0]),up(h[1],l2[0])-lo(g[0],l3[1])];
}
const hr=entropy(627n),hs=entropy(628n);
const e=up(ln(a,b)[1],BigInt(h)*l2[0]);
const l=up(ell[1],l2[0]),c=4n*(hs[1]-hr[0])+mulDivUp(p[1],l,D);
const alpha=up(ln(627n,373n)[1],l3[0]);
const E=(16n*hr[1]-4n*D+e+3n*(e>c?e:c)+11n)/12n;
assert(4n*ln(628n*373n,372n*627n)[0]>ell[1]);
assert(E<935778n*D/1000000n);
assert(e<1284n*D/1000000n&&l<14927n*D/1000000n);
assert(alpha+D/4n<723n*D/1000n);
for(const [k,v] of Object.entries({e,l,c,alpha,E}))console.log(k,Number(v)/1e32);
const cube=up(ln(1000n**3n+218n**3n,1000n**3n)[1],l2[0]);
const E3=(3n*entropy(609n)[1]-D+cube+1n)/2n;
assert(E3<934569n*D/1000000n);
console.log('E3 (two extra conditions)',Number(E3)/1e32);
assert(3n*ln(630n*391n,370n*609n)[0]*1000n>30n*l2[1]);
const e3lo=lo(ln(1000n**3n+218n**3n,1000n**3n)[0],l2[1]);
assert(3n*(entropy(630n)[1]-entropy(609n)[0])+mulDivUp(30n,p[1],1000n)<e3lo);
// Lower bound the squared modulus by (638/1000)^2, then test the first 20 lengths.
assert((137n**2n+3n*63n**2n)*1000n**2n>4n*137n**2n*638n**2n);
assert((1000n**3n+2n*638n**3n)**5n>8n*1000n**15n);
