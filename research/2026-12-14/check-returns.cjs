// Independent exact checks of the trajectory-to-mark comparison, moment
// multiplicities and the one-long-gap bound in the short return argument.
'use strict';
const assert=require('node:assert/strict');
const two=e=>1n<<BigInt(e);
function choose(n,m) {
  let q=1n;
  for(let j=1;j<=m;j++) q=q*BigInt(n+1-j)/BigInt(j);
  return q;
}
function checkWindows(k,reverse,A) {
  const X=(reverse?3n:2n)**BigInt(k);
  const result={reverse,k,A,complete:0,removed:0,retained:0,trueReturns:0,marks:0};
  // S windows start at the near endpoint and follow the unique possible
  // binary history. This includes all such histories, not just one orbit.
  const seen=new Set();
  for(let n=1n;n<=X;n+=reverse?2n:1n) {
    let x=n,num=1n,den=1n,word=0,valid=true;
    const path=[[x,num,den]];
    for(let i=1;i<=k;i++){
      if(reverse) {
        if(x%3n===0n){valid=false;break;}
        const a=x%3n===2n?1:2;
        const y=(two(a)*x-1n)/3n;
        assert.equal(3n*y+1n,two(a)*x);
        x=y;num*=two(a);den*=3n;word=word*2+a-1;
      } else {
        const odd=x%2n===1n;
        x=odd?(3n*x+1n)/2n:x/2n;
        num*=odd?3n:1n;den*=2n;word=word*2+Number(odd);
      }
      path.push([x,num,den]);
    }
    if(!valid)continue;
    result.complete++;assert(!seen.has(word));seen.add(word);
    const mult=i=>two(A)*BigInt(1+Math.min(i,k-i))**4n;
    if(path.some(([v],i)=>v*mult(i)<X)){result.removed++;continue;}
    result.retained++;
    let marks=0,returns=0;
    const groups=[1n,0n,0n,0n];
    for(let i=0;i<=k;i++) {
      const [v,l,r]=path[i];
      // Bound between the true ratio v/n and its principal factor l/r.
      assert(v*r<=2n*n*l && n*l<=2n*v*r);
      assert(2n*l*mult(i)>=r);
      if(v<=X) {
        assert(l<=two(A+1)*r);
        if(i>0)returns++;
      }
      if(i>0 && i<k && l<=two(A+1)*r) {
        marks++;
        for(let j=3;j>0;j--)groups[j]+=groups[j-1];
      }
    }
    assert(marks>=returns-1);
    for(let j=0;j<=3;j++)assert.equal(groups[j],choose(marks,j));
    result.trueReturns+=returns;result.marks+=marks;
  }
  console.log(result);
}
for(const A of [1,2]) {
  checkWindows(17,false,A);
  checkWindows(11,true,A);
}
// K_W(h) <= min(1,W^3 / floor(sqrt(h))^3).
// Integer rescaling tests the long-gap estimate for a rounded version,
// independently of any trajectory distribution.
const scale=10n**9n;
const min=(a,b)=>a<b?a:b;
let tests=0;
for(const W of [1,2,3,5,8,12]){
  const top=256;
  const K=Array.from({length:top+1},(_,h)=>h===0?0n:
    min(scale,scale*BigInt(W)**3n/BigInt(Math.floor(Math.sqrt(h)))**3n));
  const total=K.reduce((x,y)=>x+y);
  let ways=K.slice();
  for(let parts=2;parts<=8;parts++) {
    const next=Array(top+1).fill(0n);
    for(let k=parts;k<=top;k++) {
      for(let d=1;d<=k-parts+1;d++) next[k]+=K[d]*ways[k-d];
      const bound=BigInt(parts)*K[Math.ceil(k/parts)]*total**BigInt(parts-1);
      assert(next[k]<=bound);tests++;
    }
    ways=next;
  }
}
console.log({longGapChecks:tests});
