// node check-multishift-rank.cjs
'use strict';
const assert=require("node:assert/strict");
const abs=n=>n<0n?-n:n;
const pow=(b,e)=>BigInt(b)**BigInt(e);
const mod=(n,m)=>(n%m+m)%m;
function inv(a,m){
 let b=m,u=1n,v=0n;
 while(b){const q=a/b;[a,b,u,v]=[b,a-q*b,v,u-q*v];}
 assert.equal(a,1n);return mod(u,m);
}
function rankdet(M){
 const n=M.length,A=M.map(r=>[...r]);let sign=1n,r=0,D=1n;
 for(let k=0;k<n && r<n;k++){
  let i=r;while(i<n&&!A[i][k])i++;
  if(i===n)continue;
  if(i!==r){[A[i],A[r]]=[A[r],A[i]];sign=-sign;}
  for(i=r+1;i<n;i++){
   for(let j=k+1;j<n;j++){
    let x=A[r][k]*A[i][j]-A[r][j]*A[i][k];
    assert.equal(x%D,0n);A[i][j]=x/D;
   }
   A[i][k]=0n;
  }
  D=A[r][k];r++;
 }
 return [r,r===n?D*sign:0n];
}
const val=(n,b)=>{let v=0;assert(n);while(n%b===0n){n/=b;v++;}return v;};
const seq=N=>Array.from({length:N},(_,i)=>i);
const wt=[1,0,3,2];
const matrix=(n,f)=>seq(n).map(i=>seq(n).map(j=>f(i,j)));
let minors=0,ranks=0;
for(let t=2;t<=25;t++){
 for(let k=0;k<4;k++){
  const T=matrix(4,(i,j)=>pow(t,wt[(i-j+4)%4]+(i+j+k)%4));
  assert.equal(rankdet(T)[0],2+k%2);ranks++;
 }
 for(let l=1;l<4;l++){
  const A=matrix(4,(i,j)=>(i+j)%4>=4-l?BigInt(t):1n);
  for(let i=0;i<4;i++)for(let j=0;j<4;j++){
   const V=A.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j));
   assert.equal(rankdet(V)[0],3);minors++;
  }
 }
}
console.log({minors,ranks});
function code(w){
 let A=0,C=0n;
 for(const a of w){C=3n*C+pow(2,A);A+=a;}
 return [A,C];
}
function test(N,d,mu){
 const p=d+1,V=seq(d).map(i=>i===d-1?2:1);
 const L=4*N,h=seq(L).map(j=>3+mu*j+[1,1,1,-3][j%4]);
 const w=h.flatMap(e=>[...seq(e).flatMap(()=>V),2]);
 const [A,C]=code(w),R=pow(2,A+1);
 let x=mod((pow(2,A)-C)*inv(pow(3,w.length),R),R);
 const fn=code(V)[1],fd=pow(2,p)-pow(3,d);
 const DF=[];let idx=0;
 for(let i=0;i<L;i++){
  DF.push((4n*x-1n)*fd-3n*fn);
  for(let j=0;j<d*h[i]+1;j++){
   const a=w[idx++];x=(3n*x+1n)>>BigInt(a);assert.equal(x%2n,1n);
  }
 }
 assert.equal(idx,w.length);
 for(let i=0;i+1<L;i++){
   assert.equal((DF[i]-(fn-fd))*pow(3,d*h[i]+1),DF[i+1]*pow(2,p*h[i]+2));
 }
 const A0=matrix(N,(i,j)=>{
  const e=wt[(i-j+4*N)%4]+(i+j)%4;
  return DF[i+j]*pow(2,p*e)*pow(3,d*(6-e));
 });
 const [r,D]=rankdet(A0);assert.equal(r,N);
 let actual2=val(D,2n),actual3=val(D,3n);
 let bound2=0,bound3=0;
 const K=Math.floor(2*N/7);
 let k2=0,k3=1,c2=0,c3=0;
 for(let i=0;i<N;i++){
  const n=2*(N-1-i);
  bound2+=mu*p*(n*k2+k2*(k2-1)/2);
  let u=Math.min(k3,K);
  const g=l=>n*l-l*(l+1)/2;
  bound3+=mu*d*Math.min(g(u),g(K));
  if(++c2===2+k2%2){k2++;c2=0;}
  if(++c3===2+k3%2){k3++;c3=0;}
 }
 assert.ok(actual2>=bound2&&actual3>=bound3);
 console.log({N,d,mu,actual2,bound2,actual3,bound3,steps:w.length});
}
for(const [N,d,mu] of [[8,3,1],[12,4,2],[16,2,1],[20,2,1],[8,22,1]])test(N,d,mu);
// lambda < 317/200 and 23/22 above threshold (6).
assert(pow(3,200)<pow(2,317));
const a=3n*147n*1000n;
assert(23n*200n*(2n*a/3n+4n*a/25n)>22n*317n*(2n*a/3n-16n*a/147n-13n*a/1000n));

