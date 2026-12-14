"use strict";
// node check-phase-translate.cjs
const assert=require("node:assert/strict");
const two=k=>1n<<BigInt(k);
function small(){
  // m up to 2^24 handled by check-six-phase.cjs.
  let count=0,checked=0,longest=0;
  const bits=62,top=two(bits);
  const levels=Array.from({length:bits+1},(_,i)=>two(i));
  function extend(i,x,y,p){
    if(i===bits){
      count++;
      if(x<=two(24))return;
      checked++;
      let z=y,t=bits;
      while(z>=x && 2n*z<=9n*x){
        z=z%2n?(3n*z+1n)/2n:z/2n;
        assert(++t<1000);
      }
      longest=Math.max(longest,t);
      return;
    }
    const b=levels[i],yn=y%2n;
    if(p*1000n>=999n*levels[i+1]){
      extend(i+1,x+b*yn,(y+p*yn)/2n,p);
    }
    if(p*6n<=9n*levels[i+1]){
      const v=1n-yn;
      extend(i+1,x+b*v,(3n*(y+p*v)+1n)/2n,3n*p);
    }
  }
  // Prefix multiplier lies in [0.999,4.5]. The even step cannot
  // violate the upper bound and the odd step cannot violate the lower.
  extend(0,0n,0n,1n);
  assert(top*5n>two(64));
  console.log({bits,count,checked,longest});
}
function middle(){
  const Q=two(420);
  function log(a){
    let t=Q/a,i=1n,s=0n;
    while(t){s+=2n*t/i;i+=2n;t/=a*a;}
    return [s,s+3n*i+4n];
  }
  const [l,L]=log(3n),[m,M]=log(2n);
  assert(630929n*M<1000000n*l && 630930n*m>1000000n*L);
  let a=0n,b=1n,c=1n,d=1n,ratio=99999n,kmin=0;
  for(let k=65;k<300;k++){
    const low=two(k-2)*l-M,den=M*two(k-2);
    for(;;){
      const h=a+c,t=b+d;
      if(h*den<low*t){a=h;b=t;}
      else if(h*m>L*t){c=h;d=t;}
      else break;
    }
    assert(b*c-a*d===1n && a*den<low*b && c*m>L*d);
    const V=Math.ceil(k*369071/1000000);
    const max=BigInt(k+1)*two(V);
    assert(b+d>max);
    if(1000n*(b+d)/max<ratio){ratio=1000n*(b+d)/max;kmin=k;}
  }
  // At k>=300, use the independently checked CF bound
  // ||q alpha||>2^(-30)/q up to 2^60000 from check-band-code.cjs.
  let worst=-1e6;
  for(let k=300;k<=120000;k++){
    const e=Math.ceil(Math.log2(k+1))+Math.ceil(k*369071/1000000);
    assert(e<=60000 && 2*e+32<=k);
    worst=Math.max(worst,2*e+32-k);
  }
  console.log({minRatioMilli:Number(ratio),kmin,worst});
}
function tail(){
  const k=120000;
  // log2(K/S) > (k-67)/5.85 - k/6 - k/1000 - 18.
  assert(1000*6*20*(k-67)-1000*117*k-6*117*k>1000*6*117*(30+18*17));
  assert(1000*6*20-1000*117-6*117>1000*6*117/500);
  assert(18*2*500<k && k<2**17);
  // 11-th finite difference of an exponential beats the error.
  assert(11*(k+15000)+19000<1000*k/3);
  assert(11*3<1000);
  assert(2**18>24**2 && 2**24>4*6**6);
  assert(10000n*two(40)*65n<two(65));
  assert(49n**20n<10n**20n*3n**29n);
  // At every translated cut the next four phases are forced.
  // Scale by 10^6 and allow the offset e in [1,4] times a small eta
  // (in the application e >=2 eta and shifts add at most eta).
  for(const t of [630928,630930]){
    assert(t-4>1000000-t && t<900000);
    assert(2*(1000000-t)-4>1000000-t && 2*(1000000-t)<900000);
  }
  const map=[];
  for(let D=0;D<=9;D++){
    const bound=[3*Math.floor((D+6)/4),9*Math.floor((D+6)/8),Math.floor((D+6)/16)];
    assert(bound[0]<=9&&bound[1]<=9&&bound[2]===0);
    map.push(bound);
  }
  // A carry that shows the same maximum cannot simply be used at r=7.
  assert(3*Math.floor((9+7)/4)===12);
  console.log({carryAt9:map[9]});
}
function commonCorrection(){
  for(let a of [-9,0,9])for(let delta=-6;delta<=6;delta++)
    if((a-delta)%8===0)assert.equal(a,9*delta);
  // Construct twelve ordinary integer starts for a finite interval,
  // using the signed coefficients from check-six-phase.cjs.
  const c=new Map([[-10,4],[-8,5],[-5,-1],[-2,3],[0,-1],[3,-1],[6,-1],[9,-1],[11,-6]]);
  const n=26,sign=j=>j<6?1n:-1n;
  const dot=xs=>xs.reduce((s,x,j)=>s+sign(j)*x,0n);
  const word=Array.from({length:12},(_,j)=>{
    let D=[];
    for(let i=-13;i<=13;i++){
      const h=Math.ceil((i*630929-100000)/1000000),d=c.get(i)||0;
      const marked=d>0?j<d:j>=6&&j<6-d;
      D.push(h+Number(h*1000000<i*630929||marked));
    }
    return D.slice(1).map((x,i)=>BigInt(x-D[i]));
  });
  let X=word.map(bs=>{
    let x=0n,y=0n,p=1n;
    for(let i=0;i<n;i++){
      const o=bs[i];assert(o===0n||o===1n);
      const lift=(o+y)%2n;
      x+=two(i)*lift;
      y=((o?3n:1n)*(y+p*lift)+o)/2n;
      if(o)p*=3n;
    }
    return x+two(n);
  });
  const d=dot(X);assert(d%two(n)===0n);
  if(d<0n)X[0]-=d;else X[6]+=d;
  assert(dot(X)===0n);
  for(let i=0;i<n;i++){
    if(i===18){
      assert.equal(dot(X),-3n);
      assert.equal(dot(X.map(x=>x-3n*(x%2n))),0n);
    }
    X=X.map((x,j)=>{
      assert.equal(x%2n,word[j][i]);
      return x%2n?(3n*x+1n)/2n:x/2n;
    });
  }
  assert.equal(dot(X),0n);
  console.log({integerStarts:12,steps:n,rawAt18:-3,correctedAt18:0});
}
middle();tail();commonCorrection();small();
