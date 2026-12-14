'use strict';
// All constant checks use directed interval arithmetic. Fourier diagnostics below
// are numerical; they do not enter the proof.
const assert=require('node:assert/strict');
const D=10n**32n;
const floor=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y);
const ceil=(x,y)=>-floor(-x,y);
const C=(a,b=1)=>[floor(D*BigInt(a),BigInt(b)),ceil(D*BigInt(a),BigInt(b))];
const plus=([a,b],[c,d])=>[a+c,b+d],minus=([a,b],[c,d])=>[a-d,b-c];
function times([a,b],[c,d]){
  let v=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);
  return [floor(v[0],D),ceil(v[3],D)];
}
const div=(x,[c,d])=>{assert(c>0n);return times(x,[floor(D*D,d),ceil(D*D,c)])};
const gt=([a],[,b])=>assert(a>b);
function ln(x){
  assert(x[0]>=D&&x[1]<=3n*D);
  const t=div(minus(x,C(1)),plus(x,C(1))),u=times(t,t);
  let term=t,res=C(0);
  for(let i=0;i<80;i++){res=plus(res,div(term,C(2*i+1)));term=times(term,u)}
  return plus(times(C(2),res),[0n,1n]);
}
const log=x=>div(ln(x),ln(C(2)));
const r=C(609,1000),s=C(391,1000),p=div(C(1),log(C(3)));
const h=plus(times(p,log(div(C(1),r))),times(minus(C(1),p),log(div(C(1),s))));
const alpha=times(p,log(div(r,s)));
const a=minus(r,s), e=log(plus(C(1),times(a,times(a,a))));
const E=div(minus(plus(times(C(3),h),e),C(1)),C(2));
const b=C(935779,1e6),gamma=plus(div(C(1),b),times(C(3,5),minus(C(1),div(E,b))));
gt(E,C(93456898,1e8));gt(C(934569,1e6),E);
gt(C(404,1e3),alpha);gt(alpha,C(403,1e3));
gt(gamma,C(1069404,1e6));gt(div(C(1),E),C(107001,1e5));
const z=minus(div(C(1),E),C(5,1e6));
gt(C(1),times(plus(E,C(3,1e6)),z));
gt(C(2150000),plus(times(C(2e6),z),C(1)));
gt(C(5,1e6),times(C(2150000),C(2,1e12)));
gt(plus(div(C(1),b),div(minus(C(1),div(E,b)),plus(C(5,3),alpha))),C(106925,1e5));
for(let [k,v] of Object.entries({h,alpha,e,E,gamma,reciprocal:div(C(1),E)}))
  console.log(k,v.map(x=>Number(x)/1e32));
// Exact two-variable inequality for a grid of amplitudes using the collinear
// pair. The overall proof establishes why this case is extremal.
const R=609n,S=391n;
for(let u=0n;u<=250n;u++)for(let v=0n;v<=250n;v++){
  const d=R*v-S*u;
  assert((R*v+S*u)**3n+(d<0n?-d:d)**3n<=
    4n*R*S*S*u**3n+2n*R*(R*R+S*S)*v**3n);
}
function word(x,n){
  let b=0,c=0,w=0;
  for(let j=0;j<n;j++){
    const o=x%2;
    if(o){b++;c=3*c+2**j;w+=2**j}
    x=o?(3*x+1)/2:x/2;
  }
  return {b,c,w,x};
}
function testPhase(){
  let checks=0;
  for(let n=1;n<=5;n++){
    const m=2**n,Q=m**3;
    for(let x=0;x<Q;x++){
      const B=word(x,n),P=word(B.x,n),F=word(P.x,n),all=word(x,3*n);
      assert.equal(F.x,all.x);
      let A=1,v=0,i=1;
      for(const part of [B,P,F]){
        A*=3**part.b;
        let inv=1;
        for(let j=1;j<Q;j*=2)if(A*inv%(2*j)!==1)inv+=j;
        v=(v+i*part.c*inv)%Q;
        i*=m;
      }
      assert.equal((v+x)%Q,0);
      checks++;
    }
  }
  console.log('phase congruences',checks);
}
function testCubic(){
  let tests=0,ratio=0;
  const r=.609,s=1-r,k=1+(r-s)**3;
  for(let n=1;n<=9;n++){
    const N=2**n,tab=Array.from({length:n+1},()=>[]);
    for(let j=0;j<N;j++){
      const {b,c,w}=word(j,n);
      tab[b].push([c,w]);
    }
    for(let b=0;b<=n;b++)for(const offset of [0,.23457,.511])for(let mode=0;mode<=2;mode++){
      const f=tab[b].filter(([c,w])=>mode===0 || mode===1&&c%7<3 || mode===2&&w%11<7);
      let sum=0;
      for(let j=0;j<N;j++){
        let re=0,im=0;
        for(const [c,w] of f){
          const t=2*Math.PI*((c%N)*j+c*offset)/N+(mode===2?w:0);
          re+=Math.cos(t);im+=Math.sin(t);
        }
        sum+=Math.hypot(re,im)**3;
      }
      const actual=sum*(r**b*s**(n-b))**3;
      const limit=k**n;
      assert(actual<=limit+1e-9);
      ratio=Math.max(ratio,actual/limit);tests++;
    }
  }
  console.log('numerical cubic tests',tests,'max ratio',ratio);
}
testPhase(); testCubic();
