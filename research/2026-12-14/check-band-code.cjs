'use strict';
const assert=require('node:assert/strict');
const two=n=>1n<<BigInt(n);
const size=x=>x.toString(2).length;
// Smallest possible element of a simple cycle. Stop at a smaller integer,
// or (in the bounded case) when the ceiling is exceeded.
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
function small(){
  const stop=2**24;
  let max=0;
  for(let x=3;x<=stop;x+=4){
    let z=x,n=0;
    do {
      if(z>2**50){
        let b=BigInt(z);
        while(b>=x){b=T(b);assert(++n<10000);}
        break;
      }
      z=z%2?(3*z+1)/2:z/2;assert(++n<10000);
    }while(z>=x);
    if(n>max)max=n;
  }
  console.log({stop,max});
}
// For possible minima x>2^24 retained in [x,4x] the first i<=68 bits
// must have d ones with 3^d/2^i in [999/1000,4].
function four(){
  const max=68;
  let count=0,hits=0,longest=0;
  function dfs(i,x,y,H){
    if(i===max){
      count++;
      assert(x>0n&&x<two(max));
      if(x<=two(24))return;
      let t=x,n=0;
      do {t=T(t);assert(++n<10000);}while(t>=x&&t<=4n*x);
      if(n>longest)longest=n;
      if(n>max)hits++;
      return;
    }
    const D=two(i+1);
    for(let a=0n;a<=1n;a++){
      const b=a?3n:1n,h=H*b;
      if(h*1000n<999n*D||h>4n*D)continue;
      const lift=(y+a)%2n;
      dfs(i+1,x+lift*two(i),(b*(y+lift*H)+a)/2n,h);
    }
  }
  dfs(0,0n,0n,1n);
  console.log({max,count,hits,longest});
}
// ln((a+1)/(a-1)) to a strict integer enclosure.
const bits=130000,Q=two(bits);
function logAt(a){
  let t=Q/a,s=0n,j=1n;
  while(t){s+=2n*t/j;t/=a*a;j+=2n;}
  return [s,s+2n*j+4n];
}
const [a,A]=logAt(3n),[b,B]=logAt(2n);
assert(b>Q);
// alpha = log_3 2 lies between a/B and A/b.
assert((A*B-a*b)*two(129900)<B*b);
assert(a*1000000n>630929n*B && A*1000000n<630930n*b);
function cf(){
  let x=a,y=B,p=0n,q=1n,maxSmall=0n,maxAll=0n,count=0;
  const target=two(60002),little=two(52);
  while(q<target){
    const c=y/x;
    if(q<little&&c>maxSmall)maxSmall=c;
    if(c>maxAll)maxAll=c;
    [p,q]=[q,c*q+p];
    [x,y]=[y-c*x,x];count++;
  }
  console.log({count,maxSmall,maxAll,finalBits:size(q)});
  assert(maxSmall+1n<=128n && maxAll+1n<=two(27));
}
function circle(p,q,t,delta,low=false){
  const P=BigInt(p),D=BigInt(q),w=BigInt(delta),M=1000000n;
  // The arc length is delta/10^6. Shift from alpha to p/q
  // on a block of at most q terms by less than |q alpha-p|.
  for(const [u,v] of [[a,B],[A,b]]){
    const error=D*u-P*v;
    const adjust=(error<0n?-error:error)*M;
    const val=D*(w*v+(low?-adjust:adjust));
    assert(low?val>BigInt(t)*M*v:val<BigInt(t)*M*v);
  }
  let s=0,m=0,h=0;
  for(let i=0;i<q;i++){
    s+=(i*p%q<t?q:0)-t;
    m=Math.min(s,m);h=Math.max(s,h);
  }
  assert.equal(s,0);
  console.log({p,q,t,delta,low,spread:h-m});
  return h-m;
}
function checkWidths(){
  for(const [u,v,d] of [[3239,3000,69780],[4,3,261870],[574,300,590610],[37,30,190900]]){
    // delta/10^6 also includes an additive 10^-6 allowance.
    assert(BigInt(u)**1000000n<BigInt(v)**1000000n*3n**BigInt(d-1));
  }
  assert(3n**200n<two(317));
  assert(126n**2000n<125n**2000n*two(23));
  assert.equal(circle(665,1054,74,69780),2684);
  assert.equal(circle(665,1054,277,261870),2211);
  assert.equal(circle(15601,24727,1,1),24726);
  assert.equal(circle(15601,24727,1726,69780),209030);
  assert.equal(circle(15601,24727,14605,590610),235528);
  assert.equal(circle(15601,24727,5477,221539,true),235400);
  assert.equal(circle(15601,24727,4721,190900),179786);
}
const ceilLog=n=>size(BigInt(n-1));
function ranges(){
  // Round to integer upper exponents. Use explicit short-denominator
  // approximations at k=27..69 rather than CF estimates.
  let done=0;
  const U=a>>(BigInt(bits)-150n),V=(B>>(BigInt(bits)-150n))+1n;
  assert((A*V-U*b)*two(140)<V*b);
  for(let k=27;k<70;k++){
    const ratio=(2*k+1)*2**Math.floor((74*k+2684)/1054);
    const fraction=Math.ceil(125*(2*k+1)*2/(124-k));
    const top=Math.max(ratio,fraction);
    // Test all candidates separately for this k.
    for(let i=1;i<=top;i++){
      const n=BigInt(i),r=n*U%V,d=r<V-r?r:V-r;
      assert(d*two(k-3)>n*V);
    }
    done+=top;
  }
  console.log({shortChecks:done});
  let worst=-Infinity;
  for(let k=70;k<=250000;k++){
    const log=ceilLog(2*k+1);
    function verify(e){
      assert(e<=60000);
      const C=e<=50?10:30;
      worst=Math.max(worst,2*e+C+2-k);
      assert(2*e+C+2<=k,'k='+k+' e='+e);
    }
    verify(log+Math.floor((1726*k+209030)/24727));
    if(k<=120000)verify(log+Math.floor((277*k+2211)/1054));
    if(k>=40000&&k<=120000){
      const v=Math.floor((14605*k+235528)/24727);
      const h=Math.ceil((5477*(k-1)-235400)/24727);
      verify(log+v-Math.floor(83*h/200));
    }
    // Extra factor 125/3 for the number of selected windows.
    const E=ceilLog(125*(2*k+1))+Math.floor((k+24726)/24727)
      +Math.ceil((23*121+7*2000)*k/(2000*121));
    verify(E);
  }
  console.log({worst});
  // Both asymptotic majorants at k>=250000 are at most
  // (69803/10^6) k + 9 + log_2(2k+1).
  assert(1726*1000000<69803*24727);
  assert((23*121+7*2000)*500*24727+1000000*121<69803*24727*121);
  assert((69803*250000+28*1000000)*143<10*249998*1000000);
  assert(69803*143+8*143<10*1000000);
  // Additional ratio 3.7, with the same CF lower bound up to k=310000.
  for(let k=120001;k<=310000;k++){
    const e=ceilLog(2*k+1)+Math.floor((4721*k+179786)/24727);
    assert(e<=60000 && 2*e+32<k);
  }
  // These three comparisons concern the conditional 4.235 exponent only.
  assert(4721*1000000<190925*24727);
  assert((190925*310000+28*1000000)*5235<1000*309995*1000000);
  assert((190925+8)*5235<1000*1000000);
}
small();four();cf();checkWidths();ranges();
