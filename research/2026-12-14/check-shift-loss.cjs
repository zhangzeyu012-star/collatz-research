'use strict';
const assert=require('node:assert/strict');
const a=Math.log(2), b=Math.log(3), alpha=a/b, kap=a-b/2, rho=2*alpha-1;
const tri=x=>Math.max(0,1-Math.abs(1-x));
const T=x=>{const y=x%2?(3*x+1)/2:x/2;assert(Number.isSafeInteger(y));return y};
const close=(x,y,e=2e-10)=>assert(Math.abs(x-y)<e,[x,y].join(' vs '));
const get=(p,k)=>p.get(k)||0;
const add=(p,k,w)=>p.set(k,get(p,k)+w);
const push=p=>{const out=new Map();for(const [x,w] of p)add(out,T(x),w);return out};
const l1=p=>{let v=0;for(const y of p.values())v+=Math.abs(y);return v};
const diff=(p,q)=>{const d=new Map(p);for(const [x,w] of q)add(d,x,-w);return d};
let inputs=0, checked=0, cancellations=0, tiny=0;
function probe(N){
  const V=Math.log(N),s=b*Math.sqrt(V)/(2*kap**1.5),t=V/kap;
  const k0=Math.floor(t),k1=Math.ceil(t+1.5*s),k2=Math.ceil(t+4*s);
  let p=new Map(),Z=0;
  for(let x=N;x<9*N;x++){
    const w=tri(Math.log(x/N)/b)/x;
    Z+=w;if(w)p.set(x,w);
    inputs++;
  }
  for(const [x,w] of p)p.set(x,w/Z);
  close(Z,b,10/N);
  for(let i=0;i<k0;i++)p=push(p);
  // Independently check the distribution by following each original input.
  const raw=new Map();
  for(let x=N;x<9*N;x++){
    let y=x;
    for(let j=0;j<k0;j++)y=T(y);
    add(raw,y,tri(Math.log(x/N)/b)/x/Z);
  }
  close(l1(diff(p,raw)),0);
  let norm0,totalLoss=0,atTwo=0,positivePeak=0,peakPoint=0;
  for(let k=k0;k<=k2;k++){
    const q=push(p),d=diff(q,p),next=push(d);
    close(l1(diff(next,diff(push(q),q))),0);
    const abs=new Map();let fisher=0,hell=0;
    for(const [x,dx] of d){
      const u=get(p,x),v=get(q,x);
      if(u+v)fisher+=2*dx*dx/(u+v);
      hell+=4*(Math.sqrt(u)-Math.sqrt(v))**2;
      if(x>2&&k===k0&&dx>positivePeak){positivePeak=dx;peakPoint=x}
      add(abs,T(x),Math.abs(dx));
    }
    assert(fisher<=hell+1e-12&&hell<=2*fisher+1e-12);
    let loss=0;
    for(const [y,z] of abs){
      const r=z-Math.abs(get(next,y));
      const u=get(d,2*y),v=y%3===2?get(d,(2*y-1)/3):0;
      close(r,u*v<0?2*Math.min(Math.abs(u),Math.abs(v)):0);
      checked++;
      if(r>1e-16)cancellations++;
      if(r>0&&r<=1e-16)tiny++;
      loss+=r;if(k<k2&&y===2)atTwo+=r;
    }
    close(loss,l1(d)-l1(next));
    if(k<k2)totalLoss+=loss;
    if(k===k0)norm0=l1(d);
    if(k===k0||k===k1||k===k2)
      console.log('time',N,k,(s*l1(d)).toFixed(7),(s*s*fisher).toFixed(7),(s*s*hell).toFixed(7));
    if(k===k2)close(totalLoss,norm0-l1(d));
    p=q;
  }
  console.log('window',N,k0,k2,(s*totalLoss).toFixed(7),(s*atTwo).toFixed(7),peakPoint,(s*s*positivePeak).toFixed(7));
}
for(const N of [1024,8192,65536])probe(N);
console.log({inputs,checked,cancellations,tiny});

// Exact integer coefficients of the second-order clock comparison.
function binom(n,k){
  if(k<0||k>n)return 0n;
  let z=1n;
  for(let j=1;j<=k;j++)z=z*BigInt(n+1-j)/BigInt(j);
  return z;
}
let exact=0,windows=0;
for(const A of [4,8,16,32,64,128,256]){
  for(let q=A+2;q<3*A;q++){
    const ref=binom(q-1,A-1);
    assert.equal(binom(q-1,A)*BigInt(A),ref*BigInt(q-A));
    assert.equal(binom(q,A-1)*BigInt(q+1-A),ref*BigInt(q));
    exact+=2;
  }
}
for(let h=-40;h<=40;h++)for(let i=0;i<100;i++){
  const u=(i+0.25)/100,c=u+alpha*h;
  let mass=0,mean=0;
  for(let j=-30;j<=30;j++){const w=tri(c-j);mass+=w;mean+=j*w}
  close(mass,1);close(mean,c-1);windows++;
}
console.log({exact,windows});
function ratio(A,q,h,j){
  let z=1;
  while(j>0){z*=(q-A)/A;A++;j--}
  while(j<0){z*=(A-1)/(q-A+1);A--;j++}
  while(h>0){z*=q/(2*(q+1-A));q++;h--}
  while(h<0){z*=2*(q-A)/(q-1);q--;h++}
  return z;
}
for(const A of [1000,10000,100000,1000000]){
  const s=Math.sqrt(2*A)/rho;
  let scoreErr=0,lanErr=0;
  for(const x of [-1.5,-1,-0.5,0,0.5,1,1.5])for(const u of [0,.1,.4,.55,.89,.999]){
    const q=Math.round(2*A+x*Math.sqrt(2*A)),g=(q-2*A)/Math.sqrt(2*A);
    function L(h){
      const c=u+alpha*h;let v=0;
      for(let j=Math.floor(c)-1;j<=Math.floor(c);j++)v+=tri(c-j)*ratio(A,q,h,j);
      return v;
    }
    scoreErr=Math.max(scoreErr,Math.abs(s*(L(1)-L(0))-g));
    for(const z of [-1,-.5,.5,1]){
      const h=Math.round(z*s),r=h/s;
      lanErr=Math.max(lanErr,Math.abs(Math.log(L(h))-r*g+r*r/2));
    }
  }
  console.log('ratios',A,scoreErr.toFixed(7),lanErr.toFixed(7));
  assert(scoreErr<12/Math.sqrt(A)&&lanErr<20/Math.sqrt(A));
}

const ent=x=>x===0?0:-x*Math.log(x);
const H=p=>{let r=0;for(const z of p.values())r+=ent(z);return r};
function lift(N){
  // Prove convergence for these specific inputs before treating all observed
  // states except 1,2 as nonperiodic. No claim is made for other components.
  const n=Math.ceil(8*Math.log(N));
  const s=b*Math.sqrt(Math.log(N))/(2*kap**1.5);
  const finite=new Map();
  let p=new Map(),Z=0,latest=0;
  const timed=new Map();
  for(let x=N;x<3*N;x++)Z+=1/x;
  for(let x=N;x<3*N;x++){
    let y=x,z=x,h=0;
    const path=[x];
    for(let j=0;j<n;j++)path.push(T(path[j]));
    const loop=new Set([path[n]]);
    let probe=path[n],key=path[n];
    for(let j=1;j<=Math.ceil(s);j++){
      probe=T(probe);
      if(probe===path[n]){
        const first=path.findIndex(v=>loop.has(v));
        assert.equal(path[first],2);
        key='at'+first;break;
      }
      loop.add(probe);
    }
    add(finite,key,1/(Z*x));
    while(y>2){y=T(y);h++;assert(h<10000)}
    assert(y===2&&T(y)===1&&T(1)===2);
    latest=Math.max(latest,h);
    const w=1/(Z*x);
    p.set(x,w);
    if(h<=n)add(timed,'at'+h,w);
    else{
      for(let j=0;j<n;j++)z=T(z);
      add(timed,z,w);
    }
  }
  close(l1(diff(timed,finite)),0);
  console.log('finite excess',N,H(finite)-Math.log(s)-Math.log(2*Math.PI*Math.E)/2);
  const initial=H(p);
  const lifted=new Map();
  let transient=0,cycle=0;
  for(let j=0;j<latest;j++){
    if(get(p,4))add(lifted,'at'+(j+1),get(p,4));
    const q=push(p);
    for(const [y,w] of q){
      const v=get(p,2*y),u=y%3===2?get(p,(2*y-1)/3):0;
      close(u+v,w);
      const loss=ent(u)+ent(v)-ent(w);
      assert(loss>=-1e-12);
      if(y<=2)cycle+=loss;else transient+=loss;
    }
    p=q;
    if(j+1===n||j+1===latest){
      const out=new Map(lifted);
      for(const [y,w] of p)if(y>2)out.set(y,w);
      close(initial-H(out),transient);
      close(H(out)-H(p),cycle);
      if(j+1===n)close(l1(diff(out,timed)),0);
      console.log('lifted',N,j+1,...[H(p),H(out),transient,cycle].map(z=>z.toFixed(8)));
    }
  }
}
for(const N of [1024,8192,65536])lift(N);
