'use strict';
const assert=require('node:assert/strict');
// (1.5*1.0568)^2 < 1.36^3 in the uniform remainder bound.
assert((3n*10568n)**2n*100n**3n < 136n**3n*(2n*10000n)**2n);
// The second moment recurrence and the conditional entropy identity.
const phi=x=>x>0?x*Math.log2(x):0;
let numer=[1n],den=1n;
for(let b=1;b<=6;b++){
  const q=numer.length*3,ord=2*numer.length;
  const fac=(1n<<BigInt(ord))-1n,D=fac*den,tab=[];
  for(let y=0;y<q;y++){
    let j=y,v=0n;
    for(let i=0;i<ord;i++){
      v=2n*v+(j%3===2?3n*numer[((2*j-1)/3)%numer.length]:0n);
      j=j*2%q;
    }
    assert.equal(j,y);tab.push(v);
  }
  let sq=0n,prev=0n,cross=0n;
  assert.equal(tab.reduce((a,b)=>a+b),BigInt(q)*D);
  for(let i=0;i<numer.length;i++){
    assert.equal(tab[i]+tab[i+numer.length]+tab[i+2*numer.length],3n*fac*numer[i]);
    prev+=3n*fac*fac*numer[i]**2n;
  }
  for(let i=0;i<q;i++){
    const u=tab[2*i%q],v=i%3===2?3n*fac*numer[(2*i-1)/3%numer.length]:0n;
    assert.equal(2n*tab[i],u+v);
    sq+=tab[i]**2n;cross+=u*v;
  }
  assert.equal(3n*(sq-prev),2n*cross);
  numer=tab;den=D;
}
// Numerical diagnostics are separate from the integer checks above.
let f=Float64Array.of(1),K=0,Q=1,lastBit=1,third=1;
console.log('b E(D^2) increment KL h_b E(D^1.5) E(D^3)/A3^b');
for(let b=1;b<=14;b++){
  const q=3*f.length,g=new Float64Array(q);
  let y=1,h=0;
  const odd=y=>y%3===2?1.5*f[(2*y-1)/3%f.length]:0;
  for(let j=0;j<2*q/3;j++){h=h/2+odd(y);y=y%2?(y+q)/2:y/2;}
  h/=1-2**(-2*q/3);
  let a=0,d=0,l=0,c=0,bit=0,overlap=0;
  for(let j=0;j<2*q/3;j++){
    const u=h/2,v=odd(y);
    g[y]=h=u+v;
    a+=h*h;d+=phi(h);l+=h*Math.sqrt(h);c+=h**3;
    bit+=phi(h)-phi(u)-phi(v);overlap+=u*v;
    y=y%2?(y+q)/2:y/2;
  }
  a/=q;d/=q;l/=q;bit/=q;c/=q*(9/7)**b;
  assert(Math.abs(a-Q-(8/3)*overlap/q)<1e-8);
  assert(Math.abs(d-K-(Math.log2(3)-2+2*bit))<1e-8);
  assert(bit<lastBit+1e-10 && bit>=1-Math.log2(3)/2-1e-10);
  assert(c>=third-1e-10);
  console.log(b,...[a,a-Q,d,bit,l,c].map(x=>x.toFixed(8)));
  f=g;K=d;Q=a;lastBit=bit;third=c;
}
// Count cylinder multiplicities in [1/R,2/R) separately using actual
// representatives and suffix inversion. Check the negative-binomial mass.
const choose=(n,k)=>{let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;};
let tests=0;
for(const R of [2,3,4,7,9,16,31,32])for(let b=1;b<=8;b++){
  const p=3**b,n=Math.floor(Math.log2(R*p));
  assert(2**n<=R*p&&R*p<2**(n+1));
  const direct=new Uint32Array(p),inv=new Uint32Array(p);
  for(let x=1;x<2**n;x+=2){
    let z=x,d=0;
    for(let j=0;j<n;j++){if(z%2){z=3*z+1;d++;}z/=2;}
    if(d===b)direct[z%p]++;
  }
  function dfs(y,z,k,j){
    if(k===0){if(!j)inv[y]++;return;}
    for(let a=1,v=2*z;a<=j-k+1;a++,v*=2)
      if(v%3===1)dfs(y,(v-1)/3,k-1,j-a);
  }
  for(let y=1;y<=p;y++)dfs(y%p,y,b,n);
  assert.deepEqual(direct,inv);
  assert.equal(direct.reduce((x,y)=>x+y),choose(n-1,b-1));
  tests++;
}
console.log('exact inverse shell tables:',tests);
