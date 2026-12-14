'use strict';
const assert=require('node:assert/strict');
const {abs,PI,log,ceil,floor,sqrt,cos,sin,max,min,hypot}=Math;
const cap=2**21;
const spf=new Int32Array(cap+1),mu=new Int8Array(cap+1),omega=new Uint8Array(cap+1);
mu[1]=1;
const primes=[];
for(let i=2;i<=cap;i++){
 if(!spf[i]){primes.push(i);for(let j=i;j<=cap;j+=i) if(!spf[j])spf[j]=i}
 const p=spf[i],u=i/p;mu[i]=u%p?-mu[u]:0;omega[i]=1+omega[u];
}
function isPrime(n){return n>=2&&spf[n]===n}
function semi(n){return omega[n]===2&&spf[n]**2!==n}
// Dirichlet convolution in an additive basis of formal logs. Compare each prime exponent separately.
function conv(a,b){
 const n=a.length,c=new Int32Array(n);
 for(let i=1;i<n;i++)if(a[i])for(let j=1;i*j<n;j++)c[i*j]+=a[i]*b[j];
 return c;
}
let laws=0;
for(const Z of [2,4,8,16,32,64,128,256]){
 const n=Z*Z;const a=new Int32Array(n),ones=new Int32Array(n).fill(1);
 a.set(mu.subarray(0,Z));
 const b=conv(conv(a,a),ones);
 const r=Int32Array.from(a,(u,i)=>2*u-b[i]);
 const d=conv(r,ones);
 for(let i=1;i<n;i++){assert.equal(d[i],+(i===1));laws++}
 // 2a*log - a*a*1*log = (2a-a*a*1)*1*Lambda.
}
let moments=0,maxMult=0,quad=0;
for(const [M,k] of [[3,5],[10,4],[20,3],[32,3]]){
 for(const A of [Array.from({length:M},(_,i)=>M+i).filter(n=>n%2),primes.filter(x=>x>=M&&x<2*M)]){
  const D=new Map();
  function dfs(x,i){if(i===k){D.set(x,(D.get(x)||0)+1);return}
    for(const a of A)dfs(x*a,i+1)}
  dfs(1,0);
  let R=max(...D.values()),total=0;
  for(const [x,r] of D){
   let div=1;
   for(let y=x;y>1;){
    const p=spf[y];let e=0;
    do{y/=p;e++;div=div*(k+e-1)/e}while(y%p===0);
   }
   assert(r<=div+1e-6);total+=r;moments++;
  }
  assert.equal(total,A.length**k);maxMult=max(maxMult,R);
  if(A.every(isPrime)){let f=1;for(let i=2;i<=k;i++)f*=i;assert(R<=f)}
 }
}
const T=x=>x%2?(3*x+1)/2:x/2;
function state(x,k){let d=0;for(let i=0;i<k;i++){d+=x%2;x=T(x)}return [x,d]}
function hit(x,H){for(let i=0;i<=H;i++){if(x===1)return i;x=T(x);assert(Number.isSafeInteger(x))}return Infinity}
let count=0,early=0,checked=0,successful=0;
for(const M of [10,12,14,16,18,20]){
 const X=2**M,k=floor(log(X)/4),j=floor(log(X)/(log(2)-log(3)/2));
 assert(4n**BigInt(j)<=2n**BigInt(2*M)*3n**BigInt(j));
 assert(4n**BigInt(j+1)>2n**BigInt(2*M)*3n**BigInt(j+1));
 const S=new Set();
 for(const p of primes){if(p*p>=2*X)break;
    for(let q=max(p+1,ceil(X/p));q<2*X/p;q++)if(isPrime(q)){assert(!S.has(p*q));S.add(p*q)}
 }
 let c=0,h=0;
 for(let n=X;n<2*X;n++){
  assert.equal(S.has(n),semi(n));if(!semi(n))continue;
  const [y]=state(n,k),r=hit(n,j);assert.equal(r,k+hit(y,j-k));c++;h+=+(r<=j);
  if(n%19)continue;
  for(const a of [1,3,7,25]){
   const b=17,c0=1+n%23;
   const r0=12+n%8,m=a*n+b,l=m%(2**r0)+2**r0;
   const test=t=>{const [y,d]=state(t,r0),[z,f]=state(t+a*c0,r0);return y===z&&d===f};
   assert.equal(test(m),test(l));checked++;successful+=+test(l);
  }
 }
 count+=c;early+=h;console.log({M,k,j,c,h});
}
console.log({laws,moments,maxMult,count,early,checked,successful});
// Use the finite defect example: the label indicates whether the forward path hits 5.
const label=new Map([[1,0],[2,0],[5,1]]);
function g(x){
 const path=[];
 while(!label.has(x)){path.push(x);x=T(x);assert(Number.isSafeInteger(x)&&path.length<2000)}
 for(const y of path)label.set(y,label.get(x));
 return label.get(x);
}
const range=(N,p)=>Array.from({length:N},(_,i)=>i+N).filter(x=>!p||isPrime(x));
for(const [M,N] of [[16,128],[32,1024],[64,4096]]){
 for(const p of [true,false]){
 const A=range(M,p),B=range(N,p);
 const table=Array(8).fill(0),matrix=[];
 for(const m of A){
   const row=[];
   for(const n of B){const z=g(m*n);row.push(z);table[4*g(m)+2*g(n)+z]++;quad++}
   matrix.push(row);
 }
 const rows=Array.from({length:16},()=>0);
 for(let i=0;i<min(A.length,18);i++)for(let j=i+1;j<min(A.length,18);j++){
  let hist=[0,0,0,0],alt=Array(16).fill(0);
  for(let a=0;a<min(B.length,110);a++){
   const t=2*matrix[i][a]+matrix[j][a];
   for(let u=0;u<4;u++)alt[u*4+t]+=hist[u];hist[t]++;
  }
  const brute=Array(16).fill(0);
  for(let a=0;a<min(B.length,110);a++)for(let b=a+1;b<min(B.length,110);b++){
   brute[matrix[i][a]*8+matrix[j][a]*4+matrix[i][b]*2+matrix[j][b]]++;
  }
  assert.deepEqual(alt,brute);
  for(let u=0;u<16;u++)rows[u]+=alt[u];
 }
 assert.equal(table.reduce((a,b)=>a+b,0),A.length*B.length);
 console.log({M,N,p,table,patterns:rows.filter(x=>x>0).length});
 }
}
console.log({quad});
// Direct log Fourier test for a finite Fourier polynomial, no convergence approximation.
let multErr=0,tests=0;
for(const p of [true,false]) for(const alpha of [-11,-1,0,5,40]){
 const A=range(53,p),B=range(239,p);
 const factor=(A,R)=>A.reduce(([u,v],a)=>[u+cos(a)*cos(alpha*log(a/R)),v+cos(a)*sin(alpha*log(a/R))],[0,0]);
 const [a,b]=factor(A,53),[c,d]=factor(B,239);
 let x=0,y=0;
 for(const m of A)for(const n of B){
  const t=alpha*log(m*n/(53*239)),w=cos(m)*cos(n);x+=w*cos(t);y+=w*sin(t);tests++;
 }
 multErr=max(multErr,hypot(x-(a*c-b*d),y-(a*d+b*c))/(A.length*B.length));
}
assert(multErr<1e-12);console.log({tests,multErr});

let nrow=0,nentry=0,ncmp=0;
for(let j=8;j<=17;j++){
 const b=floor(Math.log2(j));let l=1;while(l*l*b<j*j)l++;
 const M=2**l,N=2**(j-l),rows=[];
 for(let m=M;m<2*M;m++){
   let x=0n;
   for(let n=N;n<2*N;n++){x=x*2n+BigInt(hit(m*n,6*j)<=6*j);nentry++}
   rows.push(x);nrow++;
 }
 const freq=Array(N+1).fill(0);
 for(const x of rows)for(const y of rows){
   let d=0,z=x^y;while(z){z&=z-1n;d++}
   freq[d]++;ncmp++;
 }
 let s=0,r=0;while(s+freq[r]<ceil(M*M/10))s+=freq[r++];
 assert.equal(freq.reduce((a,b)=>a+b,0),M*M);
 if(j===17)console.log({j,M,N,r,identical:freq[0]});
}
console.log({nrow,nentry,ncmp});
