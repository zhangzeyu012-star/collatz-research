'use strict';
const assert = require('node:assert/strict');
const {log2,log,sqrt} = Math;
const H=p=>-p*log2(p)-(1-p)*log2(1-p);
const lambda=log2(3);
const slack=[
  .76505*(1-H(.765/(.76505*lambda)))-.038,
  .765*(-log(sqrt(3)/(2**1.5-1))-.0005)/log(3)-.0373,
  1-H(.995/lambda)-.047, .22*(.75*lambda-1)-.036,
  1-.22-.765*1.0003, .001-.00061*log(3),
  .063*16-1, .049*.8-.036, .936252-.93, .936252-(2.14-1/.8)
];
assert(slack.every(x=>x>0));
console.log('minimum numeric slack',Math.min(...slack));

// A_N = E[(1-max_{1..N} M_i)_+], calculated by splitting at the unique maximum.
const N=1500, p2=[1n],p3=[1n];
for(let i=1;i<=N+1;i++){p2.push(2n*p2.at(-1));p3.push(3n*p3.at(-1));}
let up=[1n],down=[1n];
const neg=[1n], win=[0n];
for(let j=1;j<=N;j++){
  let a=0n;
  // first bit must be zero, then the reversed block of j-1 has positive sums
  for(let d=0;d<j && p3[d]<p2[j];d++)a+=up[d]*(p2[j]-p3[d]);
  win.push(a);
  const u=[],v=[];
  for(let d=0;d<=j;d++){
    u.push(p3[d]>p2[j]?(up[d-1]??0n)+(up[d]??0n):0n);
    v.push(p3[d]<p2[j]?(down[d-1]??0n)+(down[d]??0n):0n);
  }
  up=u;down=v;neg.push(v.reduce((x,y)=>x+y,0n));
}
function numerator(n){
  let a=0n;
  for(let j=1;j<=n;j++)a+=win[j]*neg[n-j]*p2[n-j];
  return a;
}
const den=p2[N]**2n,num=numerator(N);
// q=(1+sqrt(3))/(2sqrt(2)) < 967/1000, sqrt(2) < 3/2.
assert(12n*1000n**4n<(8n*967n**2n-4n*1000n**2n)**2n);
const tailDen=2n*33n*1000n**BigInt(N),tailNum=3n*967n**BigInt(N+1);
const scale=10n**18n;
const lo=scale*(num*tailDen-den*tailNum)/(den*tailDen),hi=1n+scale*num/den;
console.log('10^18 A in',lo,hi);
const mu=.75*log(3)-log(2), kappa=log(2)-.5*log(3);
console.log('approximate coefficient', (Number(lo)/1e18)**2/(mu*kappa));
let words=0;
for(let n=1;n<=17;n++){
  let total=0n;
  for(let r=0;r<2**n;r++){
    let m=0n,d=0;
    for(let j=1;j<=n;j++){
      d+=(r>>(j-1))&1;
      const s=p3[d]*p2[n-j];
      if(s>m)m=s;
    }
    if(m<p2[n])total+=p2[n]-m;
    words++;
  }
  assert.equal(total,numerator(n));
}
console.log({words});

// Check inverse formula for the even and odd landing positions.
// Enumerate backwards by costs, independently forwards by the first exit time.
function forward(x){return x%2?(3*x+1)/2:x/2;}
let pairs=0,evens=0,checks=0;
for(const U of [7,16,55,144,319]){
  const L=10, got=new Map();
  for(let x=U+1+(U%2); x<=U*2**L; x+=2){
    let v=x,odds=0;
    for(let j=1;j<=L;j++){
      odds+=v%2;v=forward(v);
      if(v<=U){got.set(x,[v,j,odds]);break;}
    }
  }
  for(let z=Math.floor(U/2)+1;z<=U;z++){
    function visit(v,s,b,Z){
      for(let a=1;a+s<=L;a++){
        const num=2**a*v-1;
        if(num%3)continue;
        const x=num/3, t=a+s, i=b+1, M=3**i/2**t;
        const z1=Z+M/3;
        assert.equal(M*x+z1,z);
        if(x<=U)continue;
        assert(M<z/U);
        assert.deepEqual(got.get(x),[z,t,i]);
        got.delete(x);
        if(z%2===0)evens++;
        pairs++;
        visit(x,t,i,z1);
      }
    }
    visit(z,0,0,0);
  }
  assert.equal(got.size,0);
}
// Verify Haar averaging with capped first k multipliers, and independence of future words.
for(let b=1;b<=5;b++){
  const bound=11,k=Math.max(1,b-1),n=5;
  for(const v of [.5,.625,.75,.9375,1]){
    let expected=0;
    function count(j,s){
      if(j===b){expected+=2**(bound-s);return;}
      for(let t=s+1;t<=bound;t++){
        if(j<k && 3**(j+1)>=v*2**t)continue;
        count(j+1,t);
      }
    }
    count(0,0);
    const mass=new Array(2**n).fill(0);
    for(let z=1;z<=3**b*2**n;z++){
      let w=0,x=z;
      for(let i=0;i<n;i++){w=w*2+x%2;x=forward(x);}
      function inverse(y,j,s){
        if(j===b){mass[w]+=2**(bound-s);return;}
        for(let a=1;s+a<=bound;a++){
          const m=2**a*y-1;
          if(m%3)continue;
          if(j<k && 3**(j+1)>=v*2**(s+a))continue;
          inverse(m/3,j+1,s+a);
        }
      }
      inverse(z,0,0);
    }
    for(const x of mass){assert.equal(x,expected);checks++;}
  }
}
console.log({pairs,evens,checks});

// Independently compute graph labels by flooding backward from 1.
function boundedGraph(Y){
  const seen=new Uint8Array(Y+1);
  const list=[1];seen[1]=1;
  for(let i=0;i<list.length;i++){
    const v=list[i];
    for(const x of [2*v,(2*v-1)/3]){
      if(Number.isInteger(x)&&x>=1&&x<=Y&&!seen[x]){
        assert.equal(forward(x),v);
        list.push(x);seen[x]=1;
      }
    }
  }
  return seen;
}
let starts=0,late=0,band=0,splits=0,overlap=0;
for(let M=5;M<=16;M++){
  const U=2**M,m=M-Math.ceil(sqrt(M)),Y=3*U;
  const ok=boundedGraph(Y);
  const words=new Set();
  let failed=0,early=0,delayed=0,window=0;
  for(let x=U;x<2*U;x++){
    let v=x,w=0,first=Infinity;
    for(let i=1;i<=M;i++){
      w=w*2+v%2;v=forward(v);
      if(v>Y&&first===Infinity)first=i;
    }
    words.add(w);
    const path=new Set();
    v=x;
    while(v!==1&&v<=Y&&!path.has(v)){path.add(v);v=forward(v);}
    assert.equal(ok[x],+(v===1));
    if(!ok[x])failed++;
    if(first<=m){assert(!ok[x]);early++;}
    if(!ok[x]&&first>m)delayed++;
    if(first>m&&first<=M){assert(!ok[x]);window++;}
    starts++;
  }
  assert.equal(words.size,U);
  assert.equal(failed-early,delayed);
  assert(window<=delayed);
  late+=delayed;band+=window;
  if(M===16)console.log({M,U,Y,failed,early,delayed,window});
}
for(const [U,B,Y] of [[100,20,150],[256,64,600],[1000,90,2500]]){
  for(let x=U+1;x<=11*U;x++){
    let v=x;
    for(let i=0;v>U;i++){assert(i<5000);v=forward(v);}
    const z=v;
    let before=false,after=false,all=false;
    for(let i=0;v>B;i++){assert(i<5000);if(v>Y)before=true;v=forward(v);}
    for(let i=0;v!==1;i++){assert(i<5000);if(v>Y)after=true;v=forward(v);}
    v=z;
    for(let i=0;v!==1;i++){assert(i<5000);if(v>Y)all=true;v=forward(v);}
    assert.equal(+all,+after+(before&&!after?1:0));
    if(before&&after)overlap++;
    splits++;
  }
}
console.log({starts,late,band,splits,overlap});

// Count valid initial blocks by dynamic programming, no orbit enumeration.
let rotations=0;
for(let m=2;m<=120;m++){
  for(let d=0;d<=m;d++){
    let row=[1n],binom=1n;
    for(let i=1;i<=m;i++){
      const next=[];
      for(let j=0;j<=Math.floor(i*d/m);j++)next.push((row[j]??0n)+(row[j-1]??0n));
      row=next;
      if(i<=d)binom=binom*BigInt(m-i+1)/BigInt(i);
    }
    assert(row[d]*BigInt(m)>=binom);
    rotations++;
  }
}
console.log({rotations});
