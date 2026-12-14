"use strict";
// node check-shift-collisions.cjs
const assert=require("node:assert/strict");
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
// Minimum period of the increment word on [S,K), by its longest border.
function shortest(D,S,K){
  let l=K-S,H=new Int32Array(l);
  const bit=j=>D[S+j+1]-D[S+j];
  for(let i=1;i<l;i++){
    let j=H[i-1];
    while(j && bit(i)!==bit(j)) j=H[j-1];
    if(bit(i)===bit(j)) j++;
    H[i]=j;
  }
  return l-H[l-1];
}
function pair(D,i,a,b){
  let x=D[a+i]-D[a],y=D[b+i]-D[b];
  return [Math.min(x,y),Math.max(x,y)];
}
// Two independent periodic changes in an otherwise balanced word.
function sparse(p,q){
  assert(gcd(p,q)===1 && 2*p>q && p<q);
  // Equivalent to p/q-1/q^2 < log_3(2) < p/q+1/q^2.
  let t=3n**BigInt(p*q-1);
  const two=1n<<BigInt(q*q);
  assert(t<two && two<9n*t);
  let a=Math.floor(Math.sqrt(q)),b=a+1,S=(a+b)*q,K=a*b*q/2;
  assert(a>=20 && K+S<q*q);
  const D=new Int32Array(K+S+1);
  let marks=0;
  for(let j=0;j<=K+S;j++){
    const m=Math.floor(j/q);
    const aHit=+(j%q===1&&(m+1)%a===0);
    const bHit=+(j%q===1&&(m+1)%b===0);
    assert(aHit+bHit<=1);
    marks+=aHit+bHit;
    D[j]=Math.floor(j*p/q)+aHit+bHit;
    if(j) assert(D[j]-D[j-1]===0 || D[j]-D[j-1]===1);
  }
  for(let i=0;i<=K;i++){
    const x=pair(D,i,0,S),y=pair(D,i,a*q,b*q);
    assert(x[0]===y[0] && x[1]===y[1]);
  }
  const minPeriod=shortest(D,S,K);
  assert(minPeriod>S);
  console.log({p,q,a,b,S,K,marks,minPeriod});
}
sparse(306,485);
sparse(665,1054);

// All 16-bit words. Compare formal monomial multisets with direct
// evaluation at u=3. Each pair contributes at most 2 per ternary digit.
// Cross-check the border computation against all candidate periods.
const n=16,S=4,K=n-S;
let colliding=0,collisionWords=0,noShort=0,maxNoShort=0;
const p3=Array.from({length:K+1},(_,i)=>3**i);
let certificate=null;
for(let bits=0;bits<2**n;bits++){
  const D=[0];
  for(let j=0;j<n;j++) D.push(D[j]+((bits>>j)&1));
  let L=1;
  for(;L<=K-S;L++){
    let ok=true;
    for(let i=S+1;i<=K-L;i++) if(D[i+L]-D[i]!==D[S+L]-D[S]) ok=false;
    if(ok) break;
  }
  assert.equal(L,shortest(D,S,K));
  let classes=new Map(),lefts=0;
  for(let a=0;a<S;a++) for(let b=a+1;b<=S;b++){
    let key="",evalKey="";
    for(let i=0;i<=K;i++){
      let [x,y]=pair(D,i,a,b);
      key+=String.fromCharCode((K+1)*x+y);
      evalKey+=","+(p3[K-D[i+a]+D[a]]+p3[K-D[i+b]+D[b]]);
    }
    const group=classes.get(evalKey);
    if(group) {
      assert.equal(group.key,key);
      lefts+=(group.size===1?2:1);
      group.size++;
    } else classes.set(evalKey,{key,size:1});
  }
  colliding+=lefts;
  if(lefts) {
    collisionWords++;
    if(L>S) {
      noShort++;
      if(lefts>maxNoShort) {
        maxNoShort=lefts;
        certificate={word:bits.toString(2).padStart(n,"0").split("").reverse().join(""),L};
      }
    }
  }
}
console.log({total:2**n,colliding,collisionWords,noShort,maxNoShort,certificate});
// Genuine independent integer starts, simultaneous endpoint sums.
for(const m of [0,1,100,1000000]){
  let left=[13,29,45,61].map(x=>x+16*m);
  let right=[6,22,38,82].map(x=>x+16*m);
  const sum=l=>l.reduce((x,y)=>x+y,0);
  const T=x=>x%2?(3*x+1)/2:x/2;
  let words=Array(8).fill("");
  assert.equal(sum(left),sum(right));
  for(let j=0;j<4;j++){
    words=left.concat(right).map((x,i)=>words[i]+String(x%2));
    left=left.map(T); right=right.map(T);
  }
  assert.deepEqual(words,["1001","1001","1001","1001","0110","0110","0110","0101"]);
  assert.equal(sum(left),sum(right));
  assert.equal(sum(left),86+36*m);
}
