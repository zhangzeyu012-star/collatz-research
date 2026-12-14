'use strict';
const assert=require('node:assert/strict');
const two=n=>1n<<BigInt(n),three=n=>3n**BigInt(n);
const abs=a=>a<0n?-a:a,mod=(a,m)=>(a%m+m)%m;
const step=x=>x&1n?(3n*x+1n)/2n:x/2n;
function inv(a,m){
  let b=1n;
  for(let t=2n;t<m;t*=2n)if((a*b)&t)b+=t;
  assert.equal(mod(a*b,m),1n);return b;
}
function word(x,n){
  let t=0,c=0n,high=true;
  for(let j=0;j<n;j++){
    if(x&1n){t++;c=3n*c+two(j);}
    x=step(x);
    if(three(t)<=two(j+1))high=false;
  }
  return {x,t,c,high};
}
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1],det=(a,b)=>a[0]*b[1]-a[1]*b[0];
const sub=(a,b,q)=>a.map((v,j)=>v-q*b[j]);
const near=(a,b)=>{
  if(b<0n)return near(-a,-b);
  if(a<0n)return -near(-a,b);
  return (2n*a+b)/(2n*b);
};
// Scaled lattice. The last two entries store coefficients in the original basis.
function lattice(M,U,I){
  let a=[I,M*U,1n,0n],b=[0n,-M*M*I,0n,1n];
  for(;;){
    if(dot(b,b)<dot(a,a))[a,b]=[b,a];
    if(abs(2n*dot(a,b))<=dot(a,a))break;
    b=sub(b,a,near(dot(a,b),dot(a,a)));
  }
  const D=det(a,b);
  assert.equal(abs(D),M*M*I*I);
  return (r,A)=>{
    const y=[0n,M*(r*I-A)];
    const h=near(det(y,b),D),j=near(det(a,y),D);
    const k=h*a[2]+j*b[2],w=h*a[3]+j*b[3],z=r+M*w;
    assert(2n*abs(k)*I<=abs(a[0])+abs(b[0]));
    assert(2n*M*abs(U*k-I*z+A)<=abs(a[1])+abs(b[1]));
    return {k,z};
  };
}
let checked=0,second=0,first=0,aligned=0;
for(const [N,U,i] of [[8,1n,0],[9,three(6),10],[10,5n**7n,9],
                      [11,three(12)*5n,14],[12,three(26),21]]){
  const M=two(N),I=two(i),A=two(201)*I+three(29),lift=lattice(M,U,I);
  const left=new Map(),right=new Map(),carries=new Set();
  assert(2n*U>=I);
  for(let k=0n;k<M;k++){
    const z=(A+U*k)/I+mod(k*k,7n)-3n;
    const {x:y,t}=word(z,N);
    let n=1;
    while(two(n)*three(word(z,n).t)<three(t))n++;
    const m=N-n,B=word(z,n),P=word(B.x,m),b=B.t,f=P.t;
    assert.equal(t,b+f);
    const xb=z%two(n),xp=B.x%two(m),zb=word(xb,n).x;
    const invb=inv(three(b),two(m));
    const rb=xb+two(n)*mod(-invb*zb,two(m)),rp=two(n)*mod(invb*xp,two(m));
    assert.equal(mod(z-rb-rp,M),0n);
    const L=lift(rb,A),R=lift(rp,0n);
    const ap=three(f)*(three(b)*L.z+B.c),dp=three(t)*R.z+two(n)*P.c;
    assert.equal(abs(ap%M)+abs(dp%M),0n);
    const w=(z-L.z-R.z)/M,v=k-L.k-R.k;
    assert.equal(y,ap/M+dp/M+three(t)*w);
    carries.add([v,w].join());
    // Test the exact collision identities even at deliberately low precision.
    for(const r of [2,Math.max(1,Math.ceil(Math.log2(3)*b))]){
      const la=[r,n,b,f,mod(ap/M,two(r))].join(),ra=[r,n,b,f,mod(dp/M,two(r))].join();
      if(left.has(la)){
        const old=left.get(la);
        if(old.xb!==xb){
          const X=U*three(b)*(L.k-old.L.k),Y=I*(ap-old.ap)/three(f);
          assert.equal(abs(Y%(I*M*two(r))),0n);
          assert.equal(X-Y,three(b)*(U*(L.k-old.L.k)-I*(L.z-old.L.z))-I*(B.c-old.c));
          first++;
        }
      }
      left.set(la,{L,ap,xb,c:B.c});
      if(right.has(ra)){
        const old=right.get(ra);
        if(old.xp!==xp){
          const X=U*three(t)*(R.k-old.R.k),Y=I*three(t)*(R.z-old.R.z),Z=I*(dp-old.dp);
          assert.notEqual(Y,0n);assert.notEqual(Y,Z);
          assert.equal(abs(Y%(I*two(n)))+abs(Z%(I*M*two(r))),0n);
          assert.equal(Y-Z,-I*two(n)*(P.c-old.c));
          assert.equal(X-Y,three(t)*(U*(R.k-old.R.k)-I*(R.z-old.R.z)));
          if(X===Y)aligned++;
          second++;
        }
      }
      right.set(ra,{R,dp,xp,c:P.c});
    }
    checked++;
  }
  console.log({N,U,i,carries:carries.size});
}
assert(first>0&&second>0&&aligned>0);
console.log({checked,first,second,aligned});
// The modular inverse construction, C=2. Check t by exact powers. The
// choice of r only selects a finite example. No large-N bounds tested here.
for(const N of [8,12,16,20,24]){
  const M=two(N);
  let t=1;
  while(three(t)<M)t++;
  const r=Math.ceil(N*(2/Math.log2(3)-1)+N**(2/3)),q=inv(three(t),two(N+r));
  const d=(three(t)*q-1n)/two(N+r);
  const groups=new Map();
  let total=0;
  function visit(j,b,c){
    if(b>t||b+N-j<t||three(b)<two(j))return;
    if(j<N){visit(j+1,b,c);visit(j+1,b+1,3n*c+two(j));return;}
    const k=mod(-c,M),e=(k+c)/M;
    assert.equal(k+c,e*M);assert(e<=BigInt(3*N+1));
    if(!groups.has(e))groups.set(e,[]);
    groups.get(e).push(k);total++;
  }
  visit(0,0,0n);
  const [e,ks]=[...groups].sort((a,b)=>b[1].length-a[1].length)[0];
  const h0=mod((-1n-e)*inv(three(t),two(r))-1n,two(r))+1n;
  const v=127n,h=h0+two(r)*v;
  let desc=0;
  for(const k of ks){
    const x=M*h+q*k;
    const w=word(x,N);
    assert(w.high&&w.t===t);
    assert.equal(w.x,three(t)*h+e+two(r)*d*k);
    const a=word(w.x,r);
    assert.equal(a.t,r);
    assert.equal(a.x,three(r)*((three(t)*h0+e+1n)/two(r)+d*k)-1n+three(r+t)*v);
    let z=a.x,j=N+r;
    while(z>x&&j<2*N+10*N**(2/3)){z=step(z);j++;}
    if(j>2*N&&j<2*N+10*N**(2/3)&&z<x)desc++;
  }
  console.log({N,r,q,total,groups:groups.size,e,chosen:ks.length,desc});
}
