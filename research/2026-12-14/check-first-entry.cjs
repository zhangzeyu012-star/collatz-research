'use strict';
const assert=require('node:assert/strict');
function T(x){ return x%2 ? (3*x+1)/2 : x/2; }
// Integer thresholds H' = ceil(H^(3/4)), using pure integer comparisons.
function nextH(H,F){
  let h=1;
  while(BigInt(h)**4n<BigInt(H)**3n)h++;
  return Math.max(h,F);
}
let states=0, stops=0, failed=0, groups=0, landings=0, bridges=0;
for(const W of [251,4096,10007,32768]){
  for(const F of [32,100,241].filter(f=>f<W)){
    const limits=[2*W];
    while(limits.at(-1)>F)limits.push(nextH(limits.at(-1),F));
    const bins=new Map();
    for(let z=W;z<2*W;z++){
      let i=0,d=0,y=z,offset=0n,p3=1n,p2=1n;
      for(let j=0;j<limits.length;j++){
        const H=limits[j];
        assert(H/2<=y && y<=H);
        assert(BigInt(y)*p2===BigInt(z)*p3+offset);
        assert(2n*offset<=BigInt(i)*p2);
        const key=[j,i,d,y].join('/');
        let row=bins.get(key);
        if(!row)bins.set(key,row={min:z,max:z,p3,p2,i});
        row.max=z;states++;
        if(H===F){stops++;break;}
        const h=limits[j+1],end=i+Math.floor(Math.log2(H));
        while(y>h && i<end){
          if(y%2){d++;p3*=3n;offset=3n*offset+p2;}
          p2*=2n;y=T(y);i++;
        }
        if(y>h){failed++;break;}
      }
    }
    for(const row of bins.values()){
      assert(2n*BigInt(row.max-row.min)*row.p3<=BigInt(row.i)*row.p2);
      groups++;
    }
  }
}
// Construct odd integer z with T^a(z)=y and large z in a chosen ternary class.
// Small depths are used here. None of the asymptotic universal constants is assumed.
for(let F=2;F<=80;F++)for(let y=Math.floor(F/2)+1;y<=F;y++)if(y%3){
  for(const residue of [1,2,4,5,7,8]){
    let a=8;
    while((2**a*y-1)%27!==3*residue)a++;
    assert(a<26);
    let z=(2**a*y-1)/3;
    assert(Number.isSafeInteger(z) && z%2===1 && z%9===residue);
    bridges++;
    const check=(x,b)=>{
      for(let i=0;i<b+a;i++){assert(x>F);x=T(x);}
      assert.equal(x,y);
      landings++;
    };
    check(z,0);
    for(let k=1;k<=6;k++){
      const u=(2**k*z-1)/3;
      if(!Number.isInteger(u))continue;
      check(u,k);
      for(let j=1;j<=6;j++){
        const v=(2**j*u-1)/3;
        if(Number.isInteger(v))check(v,k+j);
      }
    }
  }
}
console.log({states,stops,failed,groups,bridges,landings});
