'use strict';
// node check-block-entropy.cjs
const assert=require('node:assert/strict');
// Outward integer intervals, one unit is 10^-30. Multiplications here are
// nonnegative only, except for the generic signed interval subtraction.
const U=10n**30n;
function point(x){return [x,x];}
function n(x){return point(BigInt(x)*U);}
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-d,b-c];
const mul=([a,b],[c,d])=>{
  assert(a>=0n&&c>=0n);return [a*c/U,(b*d+U-1n)/U];
};
const div=([a,b],[c,d])=>{
  assert(a>=0n&&c>0n);return [a*U/d,(b*U+c-1n)/c];
};
const mx=([a,b],[c,d])=>[a>c?a:c,b>d?b:d];
function rat(x,y){return div(n(x),n(y));}
function root(m){
  let lo=0n,hi=BigInt(m)*U;
  while(hi-lo>1n){
    let u=(hi+lo)>>1n;
    if(u*u<=BigInt(m)*U*U)lo=u;
    else hi=u;
  }
  return [lo,hi];
}
function ln(x){
  // 2 sum_{i>=0} v^(2i+1)/(2i+1). v<=0.7, remaining tail below 10^-30.
  const v=div(sub(x,n(1)),add(x,n(1)));
  assert(v[1]*10n<=7n*U);
  const v2=mul(v,v); let f=v,t=n(0);
  for(let i=1;i<241;i+=2){t=add(t,div(f,n(i)));f=mul(f,v2);}
  assert(4n*U*7n**241n<10n**241n);
  return add(mul(n(2),t),[0n,1n]);
}
const ln2=ln(n(2)),ln3=ln(n(3)), log3=x=>div(ln(x),ln3);
const lambda=div(ln3,ln2),alpha=div(ln2,ln3),b=sub(lambda,n(1));
const mid=x=>Number(x[0]+x[1])/2e30;
const cases=[[9,2,22145,4515,27681],[5,1,25511,3920,32492],
             [11,2,28580,3498,36843],[6,1,31971,3127,40816]];
for(const [p,q,hMax,muMin,fMax] of cases){
  const w=div(ln(rat(p,3*q)),ln2),j=mx(n(0),sub(w,b));
  const s=sub(w,mul(n(2),j)),as=mul(alpha,s);
  const B=add(j,as),D=add(mul(rat(5,3),j),mul(rat(3,2),as));
  const H=mx(mul(rat(3,5),B),mul(rat(3,8),D));
  const F=add(mul(sub(n(1),div(alpha,n(3))),j),mul(rat(3,4),as));
  assert(H[1]<rat(hMax,100000)[0]&&F[1]<rat(fMax,100000)[0]);
  assert(div(n(1),H)[0]>rat(muMin,1000)[1]);
  console.log({R:p/q,H:mid(H),mu:mid(div(n(1),H)),F:mid(F)});
}
const g=sub(mul(n(2),b),n(1)),single=sub(n(1),mul(n(2),g));
const rate=(x,y)=>add(mul(single,log3(x)),mul(g,log3(y)));
const B2=rate(div(add(n(1),root(5)),n(2)),add(n(1),root(2)));
assert(B2[1]<rat(42549,100000)[0]);
const D2=rate(add(n(1),root(2)),div(add(n(5),root(33)),n(2)));
const H2=div(mul(B2,D2),add(B2,D2)),F2=div(rate(rat(9,4),rat(9,2)),n(2));
assert(H2[1]<rat(2765,10000)[0]&&F2[1]<rat(36,100)[0]);
console.log({B2:mid(B2),D2:mid(D2),H2:mid(H2),F2:mid(F2)});
for(const [m,k,expected] of [[1,16,[65,2929,1169]],[2,4,[77,4633,22049]]]){
  const A=[[1,0,0],[m,1,0],[2*m-1,m,1]];
  const G=A.map((row,i)=>A.map((other,j)=>(i===j?81:0)-k*row.reduce((s,x,l)=>s+x*other[l],0)));
  const [[a,b,c],[,e,f],[,,h]]=G;
  assert.deepEqual([a,a*e-b*b,a*e*h+2*b*c*f-a*f*f-e*c*c-h*b*b],expected);
}
// Check the formal elimination in three independent variables, for every
// choice of the signs in a 2-vs-2 collision normalized by sigma_0=1.
function term(M,exp,v){
  const k=exp.join(',');
  const val=(M.get(k)||0)+v;
  if(val)M.set(k,val);else M.delete(k);
}
for(let plus=0;plus<3;plus++){
  const lhs=new Map(),rhs=new Map();
  for(let mask=0;mask<8;mask++){
    const bits=[0,1,2].map(i=>mask>>i&1);
    const deg=bits.reduce((t,x)=>t+x,0);
    const e=bits.map(x=>2*x),sgn=(-1)**deg;
    term(rhs,e,sgn);term(lhs,e,sgn);
    for(let j=0;j<3;j++){
      const f=e.slice();f[j]+=1+2*(3-deg);
      term(lhs,f,j===plus?sgn:-sgn);
    }
  }
  assert.deepEqual(lhs,rhs);
}
// Verify binary sum and difference transition rules without a spectral
// assumption by exhaustively constructing all pairs of short legal words.
let total=0,patterns=0;
for(let l=2;l<=10;l++)for(let m=0;m<1<<(l-1);m++){
  if(m&(m>>1)&(m>>2))continue;
  let words=[[0],[1]];
  for(let i=0;i<l-1;i++){
    const down=m>>i&1;
    words=words.flatMap(w=>[0,1].filter(v=>down?v<=w[i]:v>=w[i]).map(v=>w.concat(v)));
  }
  for(const x of words)for(const y of words){
    total++;
    for(let i=1;i<l;i++){
      const d=x[i]-y[i],e=x[i-1]-y[i-1],s=x[i]+y[i]-x[i-1]-y[i-1];
      assert(d*e!==-1);
      assert((m>>(i-1)&1)?s<=0:s>=0);
      if(i>=2&&(m>>(i-2)&3)===3)assert(d*(x[i-2]-y[i-2])!==-1);
    }
  }
  patterns++;
}
console.log({formalIdentities:3,patterns,total});
// A single finite, nonrepeating odd segment need not have unique pair sums.
let y=71,A=0;const ys=[y],cost=[A];
for(let i=0;i<5;i++){
  y=3*y+1;
  while(y%2===0){y/=2;A++;}
  ys.push(y);cost.push(A);
}
assert.deepEqual(ys,[71,107,161,121,91,137]);
assert.deepEqual(cost,[0,1,2,4,6,7]);
assert(161*3<71*4*2);
assert.equal(ys[1]+ys[3],ys[4]+ys[5]);
const cols=[1,3,4,5];
for(let h=0;h<=1;h++){
  const ex=cols.map(i=>cost[i-h]-cost[i]);
  assert(Math.max(...ex)-Math.min(...ex)<=1);
  const z=cols.map((i,k)=>ys[i-h]*2**(ex[k]+2));
  assert.equal(z[0]+z[1],z[2]+z[3]);
  assert.deepEqual(ex.slice(0,2).sort(),ex.slice(2).sort());
}
// Enumerate all short binary cost strings and four-index identities (8).
// Test every admissible dilation on their full available forward overlaps.
let tested=0,primeChecks={3:0,5:0,7:0};
for(let word=0;word<4096;word++){
  const a=[0];for(let i=0;i<12;i++)a.push(a[i]+1+((word>>i)&1));
  for(let s=3;s<=6;s++)for(let l=1;l<s;l++)for(let r=l+1;r<s;r++){
    for(let p of [[0,l,r,s],[0,r,l,s],[0,s,l,r]]){
      function equal(i,m){
        const [b,c,d,e]=p.map(j=>m*a[j]-a[i+m*j]);
        return b===d&&c===e||b===e&&c===d;
      }
      let i=0;
      while(i+s<=12&&equal(i,1))i++;
      if(i+s<=12)continue;
      tested++;
      for(let m of [3,5,7])for(let j=0;j+m*s<=12;j++){
        assert(equal(j,m));primeChecks[m]++;
      }
    }
  }
}
// The length-12 test cannot fit the longest two dilations. Independently
// supply longer valid recurrences from a periodic base cost word.
for(let d=2;d<=12;d++){
  const a=[0];for(let i=0;i<64*d;i++)a.push(a[i]+1+((i%d)%2));
  for(let m of [1,3,5,7])for(let i=0;i+m*(d+1)<a.length;i++){
    const [b,c,f,h]=[0,d+1,1,d].map(j=>m*a[j]-a[i+m*j]);
    assert.equal(b,h);assert.equal(c,f);
    if(m>1)primeChecks[m]++;
  }
}
console.log({ys,tested,primeChecks});
