// Escape mass at the logarithmic weight. All sign tests use integer bounds.
'use strict';
const assert=require('node:assert/strict');
const K=240,B=32,bits=120n,S=1n<<bits,den=1n<<BigInt(K);
const two=i=>1n<<BigInt(i);
// Lower endpoint for log((a+1)/(a-1)), in units 2^-120.
// 96 floors lose <96 units, and the omitted geometric tail <1 unit.
function logRatio(a){
  let q=a,y=0n;
  for(let i=0;i<96;i++) {y+=2n*S/(BigInt(2*i+1)*q);q*=a*a;}
  assert(2n*S*a*a<q*(a*a-1n));
  return [y,y+97n];
}
const [l2,h2]=logRatio(3n),[l3,h3]=logRatio(2n);
// Sort all attainable log-heights up to B*log(2) exactly.
const H=[{lo:0n,hi:0n},{lo:BigInt(B)*l2,hi:BigInt(B)*h2}];
const rows=[[]];
for(let i=1;i<=K;i++){
  const a=[];
  for(let d=0;d<=i;d++){
    const power=3n**BigInt(d);
    if(power<two(i))continue;
    if(power>=two(i+B))break;
    const z={d,lo:BigInt(d)*l3-BigInt(i)*h2,hi:BigInt(d)*h3-BigInt(i)*l2};
    H.push(z);a.push(z);
  }
  rows.push(a);
}
H.sort((x,y)=>x.lo<y.lo?-1:1);
H.forEach((h,j)=>{h.id=j;if(j)assert(h.lo>H[j-1].hi);});
// Probability numerator for a hit in K bits before dropping below 0.
// Threshold runs in the open interval (height[j-1],height[j]).
function hits(j,steps=K){
  let prev=[1n],out=0n,base=0;
  for(let i=1;i<=steps;i++){
    const row=rows[i],next=[];
    let survived=0n,crossed=0n;
    const old=prev.reduce((x,y)=>x+y,0n);
    // Count any very high child too, including a jump above B*log(2).
    const first=row[0].d;
    const lost=first===base+1?prev[0]:0n;
    for(const z of row){
      if(z.id>=j)break;
      const k=z.d-base,n=(prev[k]??0n)+(prev[k-1]??0n);
      survived+=n;next.push(n);
    }
    crossed=2n*old-lost-survived;
    assert(crossed>=0n);
    out+=crossed*two(steps-i);
    if(!survived)break;
    prev=next;base=first;
  }
  return out;
}
let lo=0n,hi=0n,last=den;
for(let j=1;j<H.length;j++){
  const h=hits(j);assert(h<=last);last=h;
  lo+=h*(H[j].lo-H[j-1].hi);hi+=h*(H[j].hi-H[j-1].lo);
}
// Exact probability of never dropping below zero in the first K steps.
let dp=[1n];
for(let i=1;i<=K;i++){
  const m=rows[i][0].d;
  dp=Array.from({length:i+1},(_,d)=>d<m?0n:(dp[d]??0n)+(dp[d-1]??0n));
}
const live=dp.reduce((x,y)=>x+y);
hi+=S*(live+two(K-B));
const ratio=x=>Number(x)/Number(S*den);
console.log({K,B,levels:H.length,tail:Number(live)/Number(den),
             lower:ratio(lo),upper:ratio(hi)});
const precision=10n**8n;
console.log('outward decimal bounds / 1e8:',lo*precision/(S*den),
            (hi*precision+S*den-1n)/(S*den));
// Separate exhaustive peak counts for length 14, with no floating logs.
const small=14;
const ids=new Map();
for(let i=1;i<=small;i++)for(const z of rows[i])ids.set(3**z.d*2**(small-i),z.id);
const peakHist=Array(H.length).fill(0n);
for(let w=0;w<2**small;w++){
  let z=2**small,best=z;
  for(let i=0;i<small;i++){
    z=z*(w&(1<<i)?3:1)/2;
    if(z<2**small)break;
    if(z>best)best=z;
  }
  peakHist[best===2**small?0:ids.get(best)]++;
}
let total=0n;
for(let j=H.length-1;j>0;j--){
  total+=peakHist[j];assert.equal(hits(j,small),total);
}
assert.equal(total+peakHist[0],two(small));
console.log('matched exact hit counts over',2**small,'words');
// For each n>1 compute its first strict descent peak, capped at 2^J+1.
// The special fixed small cycle n=1 is left out throughout.
const J=22,max=2**J,unit=1n<<62n,
      nums=Array(J+1).fill(0n),counts=Array(J+1).fill(0);
let base=0,maxSteps=0;
for(let n=2;n<=max;n++){
  if(n>2**base)base++;
  let y=n,peak=n,steps=0;
  while(y>=n&&peak<=max){
    y=y%2===0?y/2:(3*y+1)/2;
    peak=Math.max(peak,y);
    steps++;if(steps>max)throw Error('cycle or long orbit requires analysis');
  }
  maxSteps=Math.max(steps,maxSteps);
  if(peak<=2**base)continue;
  const inv=unit/BigInt(n);
  for(let j=base;j<=J && 2**j<peak;j++){nums[j]+=inv;counts[j]++;}
}
const records=[];
for(let j=1;j<=J;j++){
  const a=nums[j],z=a+BigInt(counts[j]);
  const sign=a*S*den>hi*unit?'+':z*S*den<lo*unit?'-':'?';
  records.push([j,counts[j],Number(a)/Number(unit),sign]);
}
console.log('j, hits, mass without 1, certified sign vs Haar mean');
for(const r of records)console.log(...r);
console.log({maxSteps});
