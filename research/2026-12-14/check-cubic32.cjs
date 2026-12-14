'use strict';
// Outward rounded real intervals on a fixed-point lattice. No floating-point
// trigonometric or logarithmic values enter any certificate.
const assert = require('node:assert/strict');
const U=10n**70n, N=32;
function floor(x,y){assert(y>0n);return x<0n?-((-x+y-1n)/y):x/y}
const ceil=(x,y)=>-floor(-x,y);
function C(n,d=1){const v=BigInt(n)*U,h=BigInt(d);return [floor(v,h),ceil(v,h)]}
const add=([a,b],[c,d])=>[a+c,b+d],sub=([a,b],[c,d])=>[a-d,b-c];
function mul([a,b],[c,d]){
  const p=[a*c,a*d,b*c,b*d];
  return [floor(p.reduce((x,y)=>x<y?x:y),U),ceil(p.reduce((x,y)=>x>y?x:y),U)];
}
const div=(x,[a,b])=>{assert(a>0n);return mul(x,[floor(U*U,b),ceil(U*U,a)])};
const sq=x=>{const [a,b]=mul(x,x);return [a<0n?0n:a,b]};
const cu=x=>mul(sq(x),x),sum=a=>a.reduce(add,C(0));
const lt=([,b],[c])=>assert(b<c, b+' >= '+c);
const arr=(f,n=N)=>Array.from({length:n},(_,i)=>f(i));
const show=([a,b])=>Number(a+b)/2e70;
function root(x){
  assert(x>=0n);
  if(!x)return 0n;
  let a=1n<<BigInt((x.toString(2).length+1)>>1);
  for(;;){const b=(a+x/a)>>1n;if(b>=a)break;a=b}
  assert(a*a<=x && (a+1n)**2n>x);return a;
}
const sqrt=([a,b])=>[root(a*U),root(b*U)+1n];
const norm=(x,y)=>sqrt(add(sq(x),sq(y)));
function ln(x){
  assert(x[0]>=U&&x[1]<=3n*U);
  const t=div(sub(x,C(1)),add(x,C(1))),a=sq(t);
  let u=t,s=C(0);
  for(let j=1;j<241;j+=2){s=add(s,div(u,C(j)));u=mul(u,a)}
  return add(mul(C(2),s),[0n,1n]);
}
const log=x=>div(ln(x),ln(C(2)));
// 64th roots of unity from angle halving and angle addition.
const cos64=[C(1)],sin64=[C(0)];
let c=C(0);
for(let i=0;i<4;i++)c=sqrt(div(add(C(1),c),C(2)));
const s=sqrt(sub(C(1),sq(c)));
for(let i=1;i<64;i++){
  cos64.push(sub(mul(cos64[i-1],c),mul(sin64[i-1],s)));
  sin64.push(add(mul(cos64[i-1],s),mul(sin64[i-1],c)));
}
const cos=i=>cos64[(2*i)&63],sin=i=>sin64[(2*i)&63];
const phase=C(998,1000);
lt(phase,sqrt(div(add(C(1),c),C(2))));
const r=C(61,100),q=sub(C(1),r);
const w=arr(x=>{
  let v=C(1);
  for(let j=0;j<5;j++){v=mul(v,x%2?r:q);x=x%2?(3*x+1)/2:x/2}
  return v;
});
const fft=(v,h)=>arr(j=>sum(v.map((a,i)=>mul(a,h(j*i)))));
const re=fft(w,cos),im=fft(w,sin);
const z=arr(j=>norm(re[j],im[j])),M=sum(z.map(cu));
const g=arr(i=>sum(arr(j=>mul(z[j],add(mul(re[j],cos(j*i)),mul(im[j],sin(j*i)))))));
const cost=arr(i=>div(g[i],sq(w[i]))),D=arr(i=>mul(C(3,2*N),mul(cost[i],w[i])));
const J=C(664,1000),L=C(218,1000),T=C(76,100);
for(let i=0;i<N;i++)lt(J,D[i]);
const Lsq=mul(C(9,N),sum(g.map(v=>sq(sub(v,C(1))))));
lt(Lsq,sq(L));
lt(C(10345,10000),M);lt(M,C(10346,10000));
const amin=C(71,100),amid=C(83,100),amax=C(94,100);
lt(mul(cu(mul(C(N),amin)),sum(cost.map(v=>div(C(1),sq(v))))),M);
lt(L,mul(C(2),mul(J,T)));
lt(mul(M,sub(div(C(1),cu(amax)),C(1))),sub(mul(J,sq(T)),mul(L,T)));
console.log({M:show(M),Jmin:Math.min(...D.map(show)),L:show(sqrt(Lsq))});
function twoPeaks(mu,nu,rho,H,left,right){
  // Verify the support inequality for all relative phases on the grid.
  const table=cost.map(v=>cos64.map(h=>{
    const a=sqrt(add(add(sq(mu),sq(nu)),mul(mul(C(2),h),mul(mu,nu))));
    const b=mul(rho,v);
    const u=div(add(C(N),sqrt(add(C(N*N),mul(C(3),mul(b,a))))),mul(C(3),b));
    return mul(u,add(a,mul(u,sub(C(N),mul(b,u)))));
  }));
  let max=0n,count=0;
  for(let j=1;j<N;j++)for(let l=0;l<64;l++){
    const B=add(mul(rho,M),sum(arr(i=>table[i][(2*j*i+l)&63])));
    lt(B,H);if(B[1]>max)max=B[1];count++;
  }
  lt(H,mul(C(6),mul(left,mul(nu,phase)))); // implies convexity on x >= left
  const f=x=>add(cu(x),div(sq(sub(sub(H,mul(mu,x)),sq(x))),mul(C(4),mul(nu,phase))));
  lt(f(left),M);lt(f(right),M);
  console.log({count,Hmax:Number(max)/1e70,left:show(f(left)),right:show(f(right))});
}
twoPeaks(C(12,10),C(1),C(135,100),C(2984,1000),amin,amid);
twoPeaks(C(25,10),C(12,10),C(18,10),C(4208,1000),amid,amax);
// B = D + 10 P0 - 3 U* diag(0,z_1,...,z_31) U. U is the unitary DFT.
const kernel=arr(i=>div(sub(C(10),mul(C(3),sum(arr(j=>j?mul(z[j],cos(i*j)):C(0))))),C(N)));
const A=arr(i=>arr(j=>add(kernel[(i-j)&31],i===j?D[i]:C(0))).concat(arr(j=>C(+(i===j)))));
let pivot=Infinity;
for(let i=0;i<N;i++){
  const d=A[i][i];lt(C(0),d);pivot=Math.min(pivot,show(d));
  A[i]=A[i].map(v=>div(v,d));
  for(let j=0;j<N;j++)if(j!==i){
    const t=A[j][i];A[j]=A[j].map((v,k)=>sub(v,mul(t,A[i][k])));
  }
}
let maxNorm=0;
for(let j=1;j<N;j++){
  const diag=div(sum(A.map(row=>{
    const dot=h=>sum(arr(i=>mul(row[N+i],h(j*i))));
    return add(sq(dot(cos)),sq(dot(sin)));
  })),C(N));
  lt(mul(sq(T),diag),C(1));maxNorm=Math.max(maxNorm,show(diag));
}
console.log({pivot,maxNorm,maxProduct:maxNorm*show(sq(T))});
const p=div(C(1),log(C(3))),h=add(mul(p,log(div(C(1),r))),mul(sub(C(1),p),log(div(C(1),q))));
const alpha=mul(p,log(div(r,q))),e=div(log(M),C(5)),E=div(sub(add(mul(C(3),h),e),C(1)),C(2));
lt(C(9318399,1e7),E);lt(E,C(93184,1e5));lt(alpha,C(41,100));
const b=C(935779,1e6),gain=sub(C(1),div(E,b));
const gamma=add(div(C(1),b),mul(C(3,5),gain)),third=add(div(C(1),b),div(gain,add(C(5,3),alpha)));
lt(C(107314,1e5),div(C(1),E));
lt(C(107115,1e5),gamma);lt(C(107065,1e5),third);
console.log({e:show(e),alpha:show(alpha),E:show(E),power:show(div(C(1),E)),gamma:show(gamma),third:show(third)});
// Check the prefix permutation for all 5-bit words and feasible totals up to 60.
let pairs=0,paths=0;
for(let i=0;i<N;i++){
  let x=i,constant=0n,bits=0;
  for(let j=0;j<5;j++){
    if(x%2){bits++;constant=3n*constant+(1n<<BigInt(j));x=(3*x+1)/2}
    else x/=2;
  }
  for(let d=bits;d<=60;d++){
    const v=3n**BigInt(d-bits)*constant+3n**BigInt(d)*BigInt(i);
    assert.equal(v%32n,0n);pairs++;
  }
}
// Product identity for log heights, exponentiated and squared.
for(let i=1n;i<=9999n;i+=2n){
  let y=i,P=1n,Q=1n;
  for(let j=0;j<24;j++){
    const a=(3n*y+1n)/2n;P*=y;Q*=y*y;
    let m=1n;y=a;
    while(y%2n===0n){P*=y;m++;y/=2n}
    Q*=(a*y*2n)**(m-1n);
  }
  assert.equal(P*P,Q);paths++;
}
console.log({pairs,paths});
// Counterexamples for two tempting extensions. All four word weights in
// the 4-bit slice with three odd bits are constant up to a common factor.
function weight(x,b,r){
  let w=C(1),d=0;
  for(let j=0;j<b;j++){
    d+=x%2;w=mul(w,x%2?r:sub(C(1),r));x=x%2?(3*x+1)/2:x/2;
  }
  return {w,d};
}
const slice=arr(i=>i,16).filter(i=>weight(i,4,r).d===3);
assert.deepEqual(slice,[7,9,11,14]);
function sliceMoment(flip){
  return sum(arr(j=>{
    const amp=h=>sum(slice.map(i=>mul(C(i===flip?-1:1),h(2*i*j))));
    return cu(norm(amp(cos),amp(sin)));
  },16));
}
const m0=sliceMoment(-1),m1=sliceMoment(9);
lt(m0,C(171));lt(C(173),m1);
const heavy=arr(i=>weight(i,5,C(96,100)).w);
const xh=fft(heavy,cos),yh=fft(heavy,sin);
const g4=sum(arr(j=>mul(norm(xh[j],yh[j]),add(mul(xh[j],cos(4*j)),mul(yh[j],sin(4*j))))));
lt(g4,C(-13,10000));
console.log({slice,Mplus:show(m0),Mflip:show(m1),heavyGradient:show(g4)});
