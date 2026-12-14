// Finite checks of the inverse density and the critical path arguments.
'use strict';
const assert=require('node:assert/strict');
const N=11,P=3**N,p2=i=>1n<<BigInt(i),p3=i=>3n**BigInt(i);
const mod=(x,m)=>(x%m+m)%m;
const odd=x=>x/(x&-x);
const isA=x=>{
  const t=x+1n,s=(t&-t).toString(2).length-1;
  return x>0n && (odd(t)*(s%2?3n:1n))%4n===3n;
};
function directQ(x){
  let y=odd(3n*x+1n);
  while(!isA(y))y=odd(y-1n);
  return y;
}
const b=a=>((3n-BigInt(a%2+1))*p2(a)-2n)/3n;
const c=a=>(p2(a+a%2)-7n)/3n;
function cap(n){return p3(n).toString(2).length-1;}
const L=cap(N);
const table=Array.from({length:N+1},(_,i)=>new Uint8Array(3**i).fill(255));
const intercepts=new Map();
let words=0,collisions=0,bridges=0;
const U=Array(N+1).fill(0n);
// Enumerate all words with final q<=1 (including those with bad prefixes).
function visit(r,A,B,inv,w,positive){
  if(A<=cap(r)){
    words++;
    if(positive) U[r]+=p2(L-A);
    const M=p3(r),res=Number(mod(B*inv-1n,M));
    const key=[r,A,res].join('/');
    const list=intercepts.get(key)??[];
    for(const old of list) {
      assert(B!==old && (B-old)%M===0n);collisions++;
    }
    list.push(B);intercepts.set(key,list);
    table[r][res]=Math.min(A,table[r][res]);
    let y=BigInt(res);
    while(y%8n!==1n)y+=M;
    let x=(p2(A)*(y+1n)-B)/M-1n;
    assert.equal((x+1n)*M,p2(A)*(y+1n)-B);
    assert(isA(x));assert(x<=y);
    for(const a of w){
      const z=directQ(x);
      assert.equal(3n*x,p2(a)*z+c(a));x=z;
    }
    assert.equal(x,y);
  }
  if(r===N)return;
  for(let a=1;a<=L-A;a++){
    let h=inv;
    for(let k=0;k<a;k++)h=(h+h%2n*BigInt(P))/2n;
    visit(r+1,A+a,3n*B+p2(A)*b(a),h,w.concat(a),positive&&A+a<=cap(r+1));
  }
}
visit(0,0,0n,1n,[],true);
// Independent reverse Bellman recursion. A suffix of an admissible word
// need not satisfy q<=1. Use full cap L at all intermediate depths.
let prev=[0];
for(let r=1;r<=N;r++){
  const curr=new Uint8Array(3**r).fill(255);
  for(let a=1;a<=L-r+1;a++){
    const C=Number(c(a)),f=2**a;
    for(let y=0;y<curr.length;y++){
      const u=f*y+C;
      if(u%3!==0)continue;
      const cost=a+prev[(u/3)%prev.length];
      if(cost<=L&&cost<curr[y])curr[y]=cost;
    }
  }
  for(let y=0;y<curr.length;y++)
    assert.equal(curr[y]<=cap(r)?curr[y]:255,table[r][y]);
  prev=curr;
}
const histogram=Array(N+1).fill(0),E=Array(N+1).fill(0n);
for(let y=0;y<P;y++){
  let chosen=0,best=0;
  for(let r=1;r<=N;r++){
    const a=table[r][y%table[r].length];
    if(a<255 && 2**a*3**chosen<2**best*3**r) {chosen=r;best=a;}
  }
  histogram[chosen]++;
  E[chosen]+=p3(chosen)*p2(L-best);
}
const den=BigInt(P)*p2(L);
for(let r=0;r<=N;r++){
  assert(E[r]<=BigInt(P)*U[r]);
  // Each E[r] tests all competing lengths <= N, not an infinite search.
  // Earlier endpoints compare at depths <= N minus the removed suffix.
  assert(BigInt(histogram[r])*p2(L)<=E[r]);
}
console.log({N,words,collisions,histogram});
for(const r of [1,4,7,10,11])
  console.log({r,finiteE:Number(E[r])/Number(den),U:Number(U[r])/2**L});

// Count two pieces of the bridge independently by letter and bit DP.
// Compare at prescribed length, number of ones and integer terminal cost.
function letterDP(n,l,reverse){
  let dp=[1n];
  for(let i=1;i<=n;i++){
    const next=Array(l+1).fill(0n);let acc=0n;
    for(let k=1;k<=l;k++){
      acc+=dp[k-1]??0n;
      if(reverse?p2(k)>=p3(i):p2(k)<=p3(i))next[k]=acc;
    }
    dp=next;
  }
  return dp[l];
}
function bitDP(n,l,reverse){
  let dp=[1n];
  for(let k=1;k<=l;k++){
    const next=Array(n+1).fill(0n);
    for(let i=0;i<=n;i++){
      if(reverse?p2(k)<p3(i):p2(k)>p3(i))continue;
      next[i]=(dp[i-1]??0n)+((reverse&&k===l)?0n:(dp[i]??0n));
    }
    dp=next;
  }
  return dp[n];
}
function choose(n,r){
  if(r<0||r>n)return 0n;
  let q=1n;for(let i=1;i<=r;i++)q=q*BigInt(n+1-i)/BigInt(i);
  return q;
}
for(const n of [4,8,12,20,32,48,64])for(const reverse of [false,true]){
  for(let l=n;l<=2*n;l+=2){
    const z=letterDP(n,l,reverse);
    assert.equal(z,bitDP(n,l,reverse));bridges++;
    // Exact lower bound using floor(total height), as in the rotation proof.
    const floorH=reverse?(l-1-cap(n-1)-1):(cap(n)-l);
    if(floorH>0&&(!reverse||p2(l)>p3(n))){
      const L0=l-Number(reverse);
      assert(z*BigInt(L0)>=choose(L0,n-Number(reverse))*BigInt(floorH));
    }
  }
}
console.log({bridges});
// For several thresholds, compare fractional first-passage mass computed
// through complete words in either direction with the actual class union.
for(const T of [2,3,5,8]) {
  const marked=new Uint8Array(P);
  let reverseMass=0n,forwardMass=0n,pairs=0,targets=0;
  let visits=0;
  // Use all q<=1 candidates. At a first crossing, q<=1/T.
  function walk(r,A,B,inv,letters,hit){
    if(T*2**A<=3**r) {
      const mass=p2(2*(L-A));
      if(!hit)forwardMass+=mass;
      let a=0,first=true;
      for(let j=1;j<r;j++) {
        a+=letters[r-j];
        if(T*2**a<=3**j){first=false;break;}
      }
      if(first) {
        reverseMass+=mass;
        const res=Number(mod(B*inv-1n,p3(r)));
        for(let y=res;y<P;y+=3**r){marked[y]=1;visits++;}
      }
      hit=true;
    }
    if(r===N)return;
    let h=inv;
    for(let a=1;a<=L-A;a++){
      h=(h+h%2n*BigInt(P))/2n;
      walk(r+1,A+a,3n*B+p2(A)*b(a),h,letters.concat(a),hit);
    }
  }
  // nu(w)=3^r/4^A. Include the length factor in a second independent
  // check using the cost-only first-passage recurrence.
  const dp=[new Map([[0,1n]])];let massByCost=0n,weighted=0n;
  for(let r=1;r<=N;r++){
    const row=new Map();dp.push(row);
    for(const [last,count] of dp[r-1])for(let a=last+1;a<=L;a++){
      if(T*2**a<=3**r){
        massByCost+=count*p2(2*(L-a));
        weighted+=p3(r)*count*p2(2*(L-a));
      }else row.set(a,(row.get(a)??0n)+count);
    }
  }
  walk(0,0,0n,1n,[],false);
  assert.equal(reverseMass,forwardMass);assert.equal(reverseMass,massByCost);
  assert(weighted<=p2(2*L));
  for(let y=0;y<P;y++){
    let found=false;
    for(let r=1;r<=N;r++){
      if(T*2**table[r][y%table[r].length]<=3**r){found=true;pairs++;}
    }
    assert.equal(marked[y],Number(found));targets+=marked[y];
  }
  assert(targets<=visits && visits*T*T<=P);
  console.log({T,targets,visits,pairs});
}
