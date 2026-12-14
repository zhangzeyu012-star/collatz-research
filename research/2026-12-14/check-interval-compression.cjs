'use strict';
// node check-interval-compression.cjs
// All identities and rounding certificates use integer arithmetic.
const assert=require('node:assert/strict');
const two=n=>1n<<BigInt(n),three=n=>3n**BigInt(n);
const abs=x=>x<0n?-x:x;
const max=(x,y)=>x>y?x:y;
function word(w){
  let c=0n,t=1n,r=0;
  for(const a of w){if(a==='1'){c=3n*c+t;r++}t*=2n}
  return {r,c,t};
}
function states(x,n){
  let w='',X=[x],d=[0],b=0;
  for(let i=0;i<n;i++){
    let o=Number(x&1n); w+=o;b+=o;
    x=o?(3n*x+1n)/2n:x/2n; X.push(x);d.push(b);
  }
  return {w,X,d};
}
function pieces(w,mask){
  let R=[];
  for(let i=0;i<w.length;){
    let best=null;
    for(let p=1;p<=4;p++){
      const P=w.slice(i,i+p);if(P.length<p)break;
      let b=i+p;
      while(w.slice(b,b+p)===P)b+=p;
      if(b>=i+2*p && (!best||b>best.b))best={a:i,b,P};
    }
    if(best&&((mask>>(i%16))&1)===1){R.push(best);i=best.b}
    else i++;
  }
  return R;
}
const stat={examples:0,pieces:0,zero:0,parts:0,cuts:0,split:0};
function partitions(z,h){
  let rem=z.map((x,i)=>i).filter(i=>z[i]!==0n),out=[];
  stat.zero+=z.length-rem.length;
  while(rem.length){
    let best=null;
    for(let m=1;m<1<<rem.length;m++){
      const a=rem.filter((j,i)=>(m>>i)&1);
      if(best&&a.length>=best.length)continue;
      if(!a.reduce((s,j)=>s+z[j],0n))best=a;
    }
    assert(best&&best.length>=2);
    rem=rem.filter(i=>!best.includes(i));out.push(best);
  }
  if(out.length>1)stat.split++;
  for(let j=0;j+1<z.length;j++){
    assert(out.some(J=>J[0]<=j&&j<J.at(-1)));
    stat.cuts++;
  }
  let space=0;
  for(const J of out){
    let b=J.at(-1),r=J.slice(0,-1).reduce((s,i)=>s+z[i],0n);
    assert.equal(r,-z[b]);assert.equal(r%two(h[b]),0n);
    space+=h[b]-h[J[0]];stat.parts++;
  }
  assert(space>=h.at(-1));
}
function test(x,n,mask){
  const {w,X,d}=states(x,n);
  if(new Set(X.slice(0,n)).size<n)return;
  const R=pieces(w,mask);
  if(!R.length)return;
  let D=1n,P=0;
  for(const a of R){
    const {t,r,c}=word(a.P);a.den=t-three(r);a.num=c;
    D*=abs(a.den);P+=a.P.length;
  }
  assert(D%2n===1n&&D<=three(P));
  const F=R.map(a=>D/a.den*a.num);
  let h=[0,...R.map(a=>a.b)],z=[],total=0n;
  for(let i=0;i<R.length;i++){
    let a=R[i],g=a.a-h[i],{c,r,t}=word(w.slice(h[i],a.a));
    assert(c<=two(g-r)*(three(r)-two(r)));
    const B=three(r)*(i===0?D*x:F[i-1])-t*F[i]+D*c;
    assert(abs(B)<=three(P+1)*max(t,c)*(i===0?x+2n:1n));
    let coord=two(h[i])*three(d[n]-d[a.a])*B;
    z.push(coord);total+=coord;
    for(const pos of [a.a,a.b]){
      assert.equal(total,two(pos)*three(d[n]-d[pos])*(D*X[pos]-F[i]));
      assert.notEqual(total,0n);
    }
  }
  const end=h.at(-1);
  z.push(-two(end)*three(d[n]-d[end])*(D*X[end]-F.at(-1)));
  assert.equal(total+z.at(-1),0n);
  partitions(z,h);stat.examples++;stat.pieces+=R.length;
}
for(let x=1n;x<=16384n;x++)test(x,14,65535);
// Choices below cut out runs to leave nonempty gaps.
for(let x=11231n;x<13231n;x++)for(let p of [0x5555,0x3333,0xAB63,0x711F,0x7E9B])test(x,22,p);
console.log(stat);
// Smallest zero subsets need not be contiguous. Synthetic tests of the
// covering argument, without any Collatz interpretation.
for(const v of [[8,-4,-8,4],[8,0,4,1,-8,-1,-4],[6,-2,4,-4,-4]]){
  const z=v.map(x=>BigInt(x)*two(v.length));
  for(let i=1;i<v.length;i++)assert(z.slice(0,i).reduce((a,b)=>a+b,0n)!==0n);
  partitions(z,z.map((x,i)=>i));
}
// epsilon=1/32, mesh denominator=512k. Bound each weak composition count.
let bin=1n;
for(let k=1;k<=256;k++){
  for(let j=1;j<=513;j++)bin*=BigInt(513*(k-1)+j);
  let den=BigInt(k);
  for(let j=1;j<=512;j++)den*=BigInt(512*(k-1)+j);
  assert.equal(bin%den,0n);bin/=den;
  assert(bin**3n<two(32*k));
}
console.log('Synthetic covers and 256 binomial checks passed');
