"use strict";
// node check-six-phase.cjs
const assert=require("node:assert/strict");
const pow2=n=>1n<<BigInt(n);
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function atanhBounds(a,Q){
  let p=Q/a,i=1n,S=0n;
  while(p){S+=2n*p/i;p/=a*a;i+=2n;}
  return [S,S+3n*i+4n];
}
// ln 2, ln 3, ln 5 = 2 ln2 + ln(5/4)
const Q=pow2(8400);
const [l,L]=atanhBounds(3n,Q),[m,M]=atanhBounds(2n,Q);
const [w,W]=atanhBounds(9n,Q);
assert(l*1000n>693n*Q && L*1000n<694n*Q);
assert(m*1000n>1098n*Q && M*1000n<1099n*Q);
assert((2n*L+W)*1000n<1610n*Q);
assert((3n*l+w)*10n>23n*Q && (3n*L+W)*100n<231n*Q);
assert((3n*l+w+m)*10n>34n*Q && 10n*(l+m)>17n*Q);
assert(630929n*M<1000000n*l && 1000000n*L<630930n*m);
assert(427n**100000n<100n**100000n*3n**132132n);
assert(2600000n**20n*pow2(117)<25n**117n);
assert(20n*6n*(8000n-68n)>(8000n+3n+6n*17n)*117n);
let D=1n,ten=1n;
for(let n=1n;n<=10000n;n++){
  D=D/gcd(D,n)*n;
  if(n%2n===0n){ten*=10n;assert(D<=ten);}
}
for(let i=0n;i<4900n;i++){
  const x=i+1n,a=i<2500n?2500n-i:x-2500n;
  assert(250n*x*a*(4900n-i)<100n*(122500n-x)**2n);
}
assert(260n*1049n*1443n*3843n>100n**3n*1215n**2n);
assert(2425n**3n<10000n*1200n**2n);
console.log({lcmTo:10000,intervals:4900});
// Independently recover the principal parts directly from (70-x)^(-2j-1).
let poly=[1n],coeffs=0;
for(let j=1;j<=30;j++){
  for(const c of [28,30,35,35,40,42]){
    const next=Array(poly.length+1).fill(0n);
    for(let i=0;i<poly.length;i++){
      next[i]+=BigInt(c)*poly[i];next[i+1]-=poly[i];
    }
    poly=next;
  }
  const bin=[1n];
  for(let v=1;v<=2*j;v++)bin.push(bin.at(-1)*BigInt(2*j+v)/BigInt(v));
  for(let k=0;k<=2*j;k++){
    const e=BigInt(2*j-k);
    let num=0n;
    for(let i=k;i>=0;i--)num=70n*num+poly[i]*bin[k-i];
    const den=70n**BigInt(2*j+1+k);
    assert((70n*num)%(den*420n**e)===0n);
    assert((70n*pow2(j)*num)%(den*280n**e)===0n);
    if(e===0n)assert(num!==0n);
    coeffs++;
  }
}
console.log({coeffs});

// The interval [ln2/ln3 - 2^(2-k), ln2/ln3] shrinks as k grows.
// Maintain Farey neighbours strictly straddling its rational enclosure.
function fractions(){
  let a=0n,b=1n,c=1n,d=1n,iters=0,min=10000n,at=0;
  for(let k=45;k<8000;k++){
    const s=pow2(k-2),low=l*s-M,den=M*s;
    for(;;){
      const n=a+c,h=b+d;
      if(n*den<low*h){a=n;b=h;}
      else if(n*m>L*h){c=n;d=h;}
      else break;
      iters++;
    }
    assert(b*c-a*d===1n && a*den<low*b && c*m>L*d);
    const t=(b+d)/25n-1n;
    const x=t*(t-1n)*(t-2n),y=6n*pow2(k+2);
    assert(x>y);
    if(1000n*x/y<min){min=1000n*x/y;at=k;}
  }
  console.log({iters,minRatioMilli:Number(min),at});
}
fractions();
// Enumerate every possible short-gap pattern, even allowing the rotation
// angle to change independently at each gap within its rational bounds.
let blocks=0,maxGapCount=0,peak=0;
function carry(gaps,points) {
  const lo=Math.min(...points.map(p=>p[1]));
  const hi=Math.max(...points.map(p=>p[0]));
  if(hi-lo>321450)return;
  assert(gaps.length<12);
  assert(gaps.filter(s=>s===2).length<=2);
  blocks++;maxGapCount=Math.max(maxGapCount,gaps.length);
  let C=0;
  for(let i=gaps.length-1;i>=0;i--){
    C=gaps[i]===2?4*Math.floor((C+6)/3):8*Math.floor((C+6)/9);
    peak=Math.max(peak,C);assert(C<=16);
    if(points[i][0]<=lo)assert(C===0);
  }
  const [a,b]=points.at(-1);
  carry([...gaps,2],[...points,[a-261860,b-261856]]);
  carry([...gaps,3],[...points,[a+107210,b+107216]]);
}
carry([],[[0,0]]);
console.log({blocks,maxGapCount,peak});
// A formal obstruction if the width is extended to 3(2-3theta).
const witness=[[-10,-6,4],[-8,-5,5],[-5,-3,-1],[-2,-1,3],
  [0,0,-1],[3,2,-1],[6,4,-1],[9,6,-1],[11,7,-6]];
let signed=0n;
for(const [i,h,d] of witness){
  for(const v of [630928,630930]){
    const phase=h*1000000-i*v;
    assert(phase>=0 && phase<=3*(2000000-3*v));
  }
  signed+=BigInt(d)*pow2(i+10)*3n**BigInt(7-h);
}
assert(signed===0n);
function small(){
  let worst=0;
  for(let v=3;v<=2**24;v+=4){
    let x=v,j=0;
    while(x>=v){
      assert(++j<10000);
      if(x>2**50){
        let z=BigInt(x);
        while(z>=v){assert(++j<10000);z=z%2n?(3n*z+1n)/2n:z/2n;}
        break;
      }
      x=x%2?(3*x+1)/2:x/2;
    }
    worst=Math.max(worst,j);
  }
  let count=0,checked=0,longest=0;
  function extend(i,x,y,p){
    if(i===42){
      count++;
      if(x<=pow2(24))return;
      checked++;
      let z=x,t=0;
      while(z>=x && 100n*z<=427n*x){
        z=z%2n?(3n*z+1n)/2n:z/2n;
        assert(++t<5000);
      }
      longest=Math.max(t,longest);
      return;
    }
    for(const odd of [0n,1n]){
      const k=odd?3n:1n,P=p*k;
      if(P*1000n<999n*pow2(i+1) || P*100n>427n*pow2(i+1))continue;
      const lift=(odd+y)%2n;
      extend(i+1,x+pow2(i)*lift,(k*(y+p*lift)+odd)/2n,P);
    }
  }
  extend(0,0n,0n,1n);
  console.log({worst,count,checked,longest});
}
small();
