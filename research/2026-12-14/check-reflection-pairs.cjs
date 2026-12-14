// node check-reflection-pairs.cjs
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
assert(pow(3,100000)<pow(2,158497));
let tests=0;
for(let L=1;L<=16;L++){
 for(let run=0;run<3;run++){
  const b=seq(L).map(i=>BigInt((i*i+13*i+run*5)%17-8));
  for(let k=0;k<L;k++){
   const A=matrix(L,(i,j)=>b[(j-i+L)%L]*b[(j+i+k)%L]);
   const count=seq(L).filter(i=>(2*i+k)%L===0).length;
   for(let i=0;i<L;i++)assert.deepEqual(A[i],A[(2*L-i-k)%L]);
   assert(2*rankdet(A)[0]<=L+count);tests++;
  }
 }
}
console.log({reflection:tests});
function sample(R,A,B,c,d){
 const P=c+d,H=A+B;
 const word=seq(R).flatMap(j=>[A+c*j,B+d*j]);
 assert(word.every(x=>x>=0));
 const length=word.reduce((s,j)=>s+j+1,0);
 let M=pow(2,length),z=0n;
 for(const h of [...word].reverse()){
  z=mod((2n*z+1n)*pow(2,h)*inv(pow(3,h),M)-1n,M);
 }
 let x=z||M,initial=x;
 const F=[];
 for(let j=0;j<word.length;j++){
  if(j%2===0)F.push(-2n*x-1n);
  for(let t=0;t<word[j];t++){
   assert(x%2n===1n);x=(3n*x+1n)/2n;
  }
  assert(x%2n===0n);x/=2n;
 }
 F.push(-2n*x-1n);
 for(let j=0;j<R;j++){
  let h=H+j*P,a=A+c*j;
  assert.equal((F[j]-1n)*pow(3,h),pow(2,1+a)*pow(3,h-a)+pow(2,h+2)*F[j+1]);
 }
 const N=Math.floor(R/(P<0?12:3));
 const [rank,D]=rankdet(matrix(N,(i,j)=>F[i+j]));
 let bad=null;
 if(P>0&&H>0){
  const h=H-P,a=A-c,r2=Math.max(0,h+2,h+1-a),r3=Math.max(0,-h,a-h);
  const num=F[0]*pow(2,r2)*pow(3,r3)+pow(2,r2-h-2)*pow(3,r3+h)+pow(2,r2-h-1+a)*pow(3,r3+h-a);
  if(num)bad={v3:val(num,3n)-r3,naive:H-P};
 }
 if(D&&P>0){
  const K=Math.floor(N/3);
  let lb2=0,lb3=0;
  for(let i=0;i<N;i++){
   const n=2*(N-1-i),k=Math.floor(i/2),l=Math.min(k+1,K);
   lb2+=H*k+P*(n*k+k*(k-1)/2);
   const f=j=>H*j+P*(n*j-j*(j+1)/2);
   lb3+=Math.min(f(l),f(K))-Math.max(0,K-2*i)*H-(H+R*P);
  }
  assert(val(D,2n)>=lb2);assert(val(D,3n)>=lb3);
 }
 console.log({R,A,B,c,d,length,bits:initial.toString(2).length,N,rank,bad});
}
for(const row of [[30,3,2,1,2],[30,29,2,-1,8],[24,20,13,1,1],[24,2,48,2,-2],[48,48,50,-1,0],[30,0,0,0,0]])sample(...row);

