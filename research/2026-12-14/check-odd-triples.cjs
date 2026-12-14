'use strict';
const assert=require('node:assert/strict');
// Natural logs with downward and upward integer rounding.
const D=10n**32n;
function ln(a,b){
  assert(b<=a&&a<=3n*b);
  let u=0n;
  for(let j=1n;j<=159n;j+=2n)u+=2n*D*(a-b)**j/((a+b)**j*j);
  return [u,u+81n];
}
const l2=ln(2n,1n);
function lg(a,b){
  let n=0n;
  while(a>=2n*b){n+=D;b*=2n;}
  const [x,y]=ln(a,b);
  return [n+x*D/l2[1],n+(y*D+l2[0]-1n)/l2[0]];
}
function entropyUpper(d){
  return 3n*lg(d,1n)[1]+(3n*(d-1n)*D-(d*d-1n)*lg(6n,1n)[0])/(d*d)+1n;
}
const [L,U]=lg(3n,1n),H=entropyUpper(2n),K=entropyUpper(3n);
for(const [a,b,upper,lower] of [[9,2,222830,4487],[23,5,231583,4318],
                                [19,4,244362,4092],[5,1,264789,3776],[81,16,269736,3707]]){
  const [wl,wu]=lg(BigInt(a),BigInt(3*b));
  const jl=wl-U+D>0n?wl-U+D:0n,ju=wu-L+D;
  const num=(wu-2n*jl)*H+ju*K,den=3n*L*D;
  assert(1000000n*num<BigInt(upper)*den&&BigInt(lower)*num<1000n*den);
  console.log({a,b,F:Number(num)/Number(den)});
}
assert(3**2>2**3&&3**5<2**8);
// At a possible departure from zero, the subsequent h values are 2,1,2.
let tests=0;
for(const d1 of [1,-1])for(let u=-3;u<=3;u++)for(let v=-3;v<=3;v++){
  const d2=(3*d1+u)/4,d3=(3*d2+v)/2;
  if(!Number.isInteger(d2)||!Number.isInteger(d3)||3*d3%4!==0)continue;
  assert(d3===0&&Math.abs(d2)<=1);tests++;
}
console.log({localChecks:tests});
// Try to break the local reset if r=4 or the allowed arc is widened.
// State uses the counts of f=1 in the positive and negative columns.
// The witnesses are formal, not Collatz orbits.
function witness(r,a,b){
  let x=1001n,y=1000n;
  let states=[{d:0,p:0,m:0,hit:false,path:[]}];
  for(let i=0;i<150;i++){
    const forced=x*BigInt(b)>=y*BigInt(a),h=3n*x>=4n*y?2:1;
    const next=new Map();
    for(const st of states){
      for(let p=forced?r:0;p<=r;p++)for(let m=forced?r:0;m<=r;m++){
        if(p<st.p||m<st.m)continue;
        const d=(3*st.d+p-m)/2**h;
        if(!Number.isInteger(d)||Math.abs(d)>30)continue;
        const hit=st.hit||(forced&&st.d!==0);
        const path=st.path.concat([[st.d,p,m,h,+forced]]);
        if(hit&&forced&&d===0){console.log({r,a,b,steps:i+1},JSON.stringify(path));return;}
        const u=h===1?p:0,v=h===1?m:0;
        next.set([d,u,v,hit].join(),{d,p:u,m:v,hit,path});
      }
    }
    x*=3n;y*=2n**BigInt(h);states=[...next.values()];
  }
  throw Error('no local witness');
}
witness(4,151,100);
witness(3,17,10);
