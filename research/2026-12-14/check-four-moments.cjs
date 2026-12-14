'use strict';
const assert=require('node:assert/strict');
const two=n=>1n<<BigInt(n),three=n=>3n**BigInt(n);
const mod=(a,m)=>(a%m+m)%m;
function inv(a,m){
  let b=1n;
  for(let t=2n;t<m;t*=2n)if((a*b)&t)b+=t;
  assert.equal(mod(a*b,m),1n);return b;
}
const D=10n**32n;
function ln(a,b){
  assert(a>=b&&a<=3n*b);
  let s=0n;
  for(let i=1n;i<=159n;i+=2n)s+=2n*D*(a-b)**i/((a+b)**i*i);
  return [s,s+81n];
}
const l2=ln(2n,1n),l3=ln(3n,1n);
const d=5000n,b=3119n,c=d-b;
// h = (ln(1/(1-r)) - (ln 2/ln 3) ln(r/(1-r)))/ln 2
const hUp=ln(d,c)[1]-(l2[0]*ln(b,c)[0])/l3[1];
const term=ln(d**4n+(b-c)**4n,d**4n)[1];
const top=4n*hUp-l2[0]+term,bot=3n*l2[0];
assert(top*1000000n<935287n*bot);
console.log('coefficient upper bound (display)',Number(top)/Number(bot));
const step=x=>x&1n?(3n*x+1n)/2n:x/2n;
function block(x,n){
  const input=x;
  let t=0,C=0n;
  for(let j=0;j<n;j++){
    if(x&1n){t++;C=C*3n+two(j);}
    x=step(x);
  }
  assert.equal(three(t)*input+C,two(n)*x);
  return {t,C,x};
}
function energy(tab){
  const a=Array(tab.length).fill(0n);
  for(let j=0;j<a.length;j++)if(tab[j])
    for(let k=0;k<a.length;k++)if(tab[k])
      a[(k+j)%a.length]+=tab[j]*tab[k];
  return a.reduce((v,x)=>v+x*x,0n);
}
let tests=0,segments=0;
for(let n=1;n<=9;n++){
  const M=two(n),all=Array(Number(M)).fill(0n);
  const tabs=Array.from({length:n+1},()=>all.slice());
  for(let x=0n;x<M;x++){
    const {t,C}=block(x,n);
    const w=b**BigInt(t)*c**BigInt(n-t);
    assert.equal(tabs[t][C%M],0n);
    tabs[t][C%M]=all[x]=w;
  }
  const bound=((d**4n+(b-c)**4n)/2n)**BigInt(n);
  const real=energy(all);assert(real<=bound);
  for(const tab of tabs){assert(energy(tab)<=real);tests++;}
  if(n>5)continue;
  const X=two(173)+three(17);
  for(let x=X;x<X+two(3*n);x++){
    let y=x,total=0,s=x;
    for(let j=1;j<=4;j++){
      const {t,C,x:z}=block(y,n);
      y=z;total+=t;
      s+=C*inv(three(total),two((5-j)*n))*two((j-1)*n);
    }
    assert.equal(s%two(4*n),0n);segments++;
  }
}
console.log({tests,segments});
