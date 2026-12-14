'use strict';
// Rigorous outward bounds for sum D_b(y)/(y(3y+1)) over ALL positive odd y.
// The integer calculations in the large loops stay below 2^53.
const assert=require('node:assert/strict');
const S=2**35, bigS=BigInt(S),maxDepth=14;
assert(4*S*2**maxDepth<2**53);
const unit=10n**9n;
const ceil=(x,y)=>(x+y-1n)/y;
const dec=(n)=>String(n/unit)+'.'+String(n%unit).padStart(9,'0');
// kappa = atanh(1/7), use 10 odd terms with a geometric tail.
let klo=0n,khi=0n,pow=7n;
const scale=10n**20n;
for(let i=0;i<10;i++){
  const d=BigInt(2*i+1)*pow;
  klo+=scale/d;khi+=ceil(scale,d);pow*=49n;
}
khi+=ceil(49n*scale,48n*21n*pow);
assert(klo*unit>143841036n*scale&&khi*unit<143841037n*scale);

// g(y) = g(2y)/2 + (3/2) [y=2 mod 3] f((2y-1)/3).
// Starting from zero, make at least 60 updates, then a complete cycle.
function layer(f){
  const n=f.length,q=3*n,g=new Float64Array(q);
  let y=1,h=0;
  const count=2*n*(1+Math.ceil(60/(2*n)));
  for(let i=0;i<count;i++){
    const add=y%3===2?3*f[((2*y-1)/3)%n]:0;
    h=Math.floor((h+add)/2);
    g[y]=h;
    y=y%2?(y+q)/2:y/2;
  }
  assert.equal(y,1);
  return g;
}
function loss(f,err){
  const q=f.length,N=q*Math.ceil(65536/q);
  assert((2*N)*(6*N+1)<2**53);
  let low=0,head=0;
  for(let y=1;y<2*N;y+=2){
    const num=f[y%q],den=y*(3*y+1);
    let t=Math.floor(num/den);
    if(t*den>num)t--;
    assert(t*den<=num&&(t+1)*den>num);
    low+=t;
    if(y<2*q)head+=t;
  }
  assert(Number.isSafeInteger(low));
  // At most N floors. Sum 1/(y(3y+1)) < 1. The tail beginning at
  // y = 2N+1 has mass <= sum_{j>=0} q/(12(N+jq)^2) <= 1/(6N).
  return [BigInt(low)*unit/bigS,
    ceil(BigInt(low+N+err)*unit,bigS)+ceil(unit,6n*BigInt(N)),
    BigInt(head)*unit/bigS,ceil(BigInt(head+q+err)*unit,bigS)];
}
let f=Float64Array.of(S),err=0;
const bounds=[];
for(let b=0;b<=maxDepth;b++){
  if(b){
    f=layer(f);
    // Contributions from the previous layer arise every second update.
    // Initial error <= S*2^b/2^60 < 1, rounding < 2, inherited <= 2*err.
    err=2*err+3;
  }
  const [lo,hi,hl,hh]=loss(f,err);
  bounds.push([lo,hi,hl,hh]);
  console.log('b',b,'K_b in',dec(lo),dec(hi),'head in',dec(hl),dec(hh));
}
for(let i=0;i<=12;i++)assert(bounds[i][0]>143841037n);
for(let i=13;i<=14;i++)assert(bounds[i][1]<143841036n);
assert(bounds[1][1]<bounds[0][0]&&bounds[1][1]<bounds[2][0]);

// Exact dyadic weights. Check the first-loss identity at fixed total cost.
// For a path with j steps and total cost l, the surviving weight is
// 3^j/(2^l y_j). Loss at that point is the difference to the next weight.
let paths=0,terms=0;
for(let x=1n;x<4000n;x+=2n){
  let y=x,A=0n,B=1n;
  const trail=[];
  for(let j=0;j<12;j++){
    const z=y;
    y=3n*z+1n;
    while(!(y&1n)){A++;y>>=1n;}
    const n0=B,d0=(1n<<(trail.length?trail.at(-1).cost:0n))*z;
    B*=3n;
    const den=(1n<<A)*y;
    assert.equal((n0*den-B*d0)*(3n*z+1n),n0*den);
    trail.push({cost:A});terms++;
  }
  paths++;
}
console.log({paths,terms});

// Integer numerators, fixed cost. Verify the moving boundary formula for
// the joint signed measures. Multiply both sides by y*2^s everywhere.
const cap=15,depth=7;
const table=Array.from({length:depth+1},(_,b)=>
  Array.from({length:cap+1},()=>new Int32Array(3**b)));
table[0][0][0]=1;
let wordCount=0;
// For a forward word y=(3^b*x+c)/2^s, record c*2^-s modulo 3^b.
function forward(b,s,c){
  if(b===depth)return;
  const m=3**(b+1),cc=3*c+2**s;
  let r=cc%m;
  for(let j=1;j<=cap;j++){
    r=(r+(r%2)*m)/2;
    if(j<=s)continue;
    table[b+1][j][r]+=m;
    wordCount++;
    forward(b+1,j,cc);
  }
}
forward(0,0,0);
function level(b,y,s){return table[b][s][y%(3**b)];}
function diff(b,y,s){
  let r=level(b,y,s);
  for(let i=0;i<s;i++)r-=level(b-1,y,i);
  return r;
}
function precision(y){let k=1;while(3**(k+1)<=y)k++;return k;}
let comparisons=0,nonzero=0;
for(let b=2;b<=depth;b++)for(let y=1;y<2*3**b;y+=2){
  for(let s=b;s<=cap;s++){
    const lhs=b>precision(y)?diff(b,y,s):0;
    let propagated=0,source=0;
    for(let a=1;a<=s;a++){
      const x=(2**a*y-1)/3;
      if(!Number.isInteger(x))continue;
      const v=3*diff(b-1,x,s-a);
      if(b-1>precision(x))propagated+=v;
      if(precision(y)<=b-1&&b-1<=precision(x))source+=v;
    }
    assert.equal(lhs,propagated+source);
    if(source!==0)nonzero++;
    comparisons++;
  }
}
console.log({wordCount,comparisons,nonzero});

// Enumerate positive compositions by their total cost. Test the periodic
// diagonal once per word. Include repeats, deduplicate by the initial value.
const cycles=new Set();
let tested=0,fixed=0;
function closure(s,r,c){
  if(s>0){
    tested++;
    const d=(1n<<BigInt(s))-3n**BigInt(r);
    if(d>0n&&c%d===0n){
      const y=c/d;
      assert(y>0n&&y%2n===1n);
      let z=y,cost=0;
      for(let i=0;i<r;i++){
        z=3n*z+1n;
        while(z%2n===0n){z>>=1n;cost++;}
      }
      assert.equal(z,y);assert.equal(cost,s);
      cycles.add(y);fixed++;
    }
  }
  for(let a=1;s+a<=maxDepth;a++)closure(s+a,r+1,3n*c+(1n<<BigInt(s)));
}
closure(0,0,0n);
assert.deepEqual([...cycles],[1n]);
assert(bounds[12][2]>143841037n);
assert(bounds[13][3]<143841036n&&bounds[14][3]<143841036n);
console.log({tested,fixed,cycles:[...cycles]});
