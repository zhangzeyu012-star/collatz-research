'use strict';
const assert=require('node:assert/strict');
const T=x=>x%2?(3*x+1)/2:x/2;
const birth=x=>x%6===1||x%6===3;
// Add vertices in increasing order. Each disjoint-set root is its minimum.
function pairs(N) {
  const par=new Uint32Array(N+1),death=new Uint32Array(N+1);
  for(let x=1;x<=N;x++)par[x]=x;
  function root(x){
    while(x!==par[x]){par[x]=par[par[x]];x=par[x];}
    return x;
  }
  let births=0,deaths=0,cycles=0;
  const ratio=new Map(),roots=new Set();
  const samples=[];
  for(let y=1;y<=N;y++){
    const a=y%3===2?root((2*y-1)/3):0;
    const b=y%2===0?root(y/2):0;
    if(!a&&!b){
      assert(birth(y));births++;roots.add(y);
    }else if(a&&b){
      assert.equal(y%6,2);
      if(a===b){cycles++;par[y]=a;}
      else{
        const m=Math.max(a,b);
        par[m]=par[y]=Math.min(a,b);
        assert(!death[m]&&roots.delete(m));death[m]=y;deaths++;
        const key=y/m;
        if(key<81/32&&samples.length<16)samples.push([m,y]);
      }
    }else par[y]=a||b;
    if(y<=300||!(y&(y-1))){
      assert.equal(roots.size,births-deaths);
      assert.equal(roots.size,births-Math.floor((y+4)/6)+cycles);
      if(y<=300){
        // Independent connected-component search on each finite truncation.
        const visited=new Set(),small=new Set();
        for(let v=1;v<=y;v++){
          if(visited.has(v))continue;
          small.add(v);
          const queue=[v];
          while(queue.length){
            const z=queue.pop();
            if(z>y||visited.has(z))continue;
            visited.add(z);
            queue.push(T(z),2*z);
            if(z%3===2)queue.push((2*z-1)/3);
          }
        }
        assert.deepEqual(small,roots);
      }
      if(y>=16384){
        let mass=0;
        for(const r of roots)mass+=1/r;
        console.log({y,cycles,components:roots.size,massMinusOne:mass-1});
      }
    }
  }
  let rest=0;
  let best=[0,0],accepted=0;
  for(let x=2;3*x<=N;x++)if(birth(x)){
    const bound=2*Math.ceil(Math.log2(2*x))+1;
    let y=x,steps=0,peak=x,local=Infinity;
    while(y>=x&&y<3*x){
      steps++;assert(steps<=bound);
      peak=Math.max(peak,y);y=T(y);
    }
    if(y<x)local=peak;
    if(steps>best[1])best=[x,steps];
    peak=x;y=x;steps=0;
    while(y>=x&&y<3*x){
      steps++;assert(steps<=bound);
      peak=Math.max(peak,y);
      if(y%3===2)y=(2*y-1)/3;
      else y*=2;
    }
    if(y<x)local=Math.min(local,peak);
    if(isFinite(local))accepted++;
    assert.equal(local,death[x]&&death[x]<3*x?death[x]:Infinity);
  }
  console.log({tripleCheck:Math.floor(N/3),accepted,best});
  for(let x=2;x*81<=32*(N-10);x++)if(birth(x)){
    let key='',d;
    if(x%4===1){key='3/2';d=(3*x+1)/2;}
    else if(x%9===4){key='2';d=2*x;}
    else if(x%16===3||x%32===11){key='9/4';d=(9*x+5)/4;}
    else {assert(!death[x]||32*death[x]>=81*x);rest++;continue;}
    assert.equal(death[x],d);
    ratio.set(key,1+(ratio.get(key)||0));
  }
  console.log({N,cycles,births,deaths,early:[...ratio],rest,samples});
}
// Formal model. Each active cylinder contributes a difference of two
// envelopes. Compute derivative jumps exactly with denominator 6^k.
function spectrum(k){
  const groups=new Map(),den=6n**BigInt(k);
  const P=Array.from({length:k+1},(_,j)=>3**j);
  const id=(d,r)=>P[d]+r;
  function visit(i,d,r,M,S,e,j){
    if(i&&S>1){
      const key=id(d,r);
      if(!groups.has(key))groups.set(key,{d,r,ws:[]});
      groups.get(key).ws.push({M,S,i,d,e,j});
    }
    if(i===k)return;
    for(const a of [0,1]){
      const t=a?1.5:.5,D=d+a;
      if(M*t<1)continue;
      let R=a?3*r+1:r;
      if(R%2)R+=P[D];
      visit(i+1,D,R/2,M*t,Math.min(t,S*t),S<1?e+a:a,S<1?j+1:1);
    }
  }
  visit(0,0,0,1,Infinity,0,0);
  const jumps=new Map();
  const change=(p,q,z)=>{
    if(p===0&&q===0)return;
    const h=p+','+q;
    jumps.set(h,(jumps.get(h)||0n)+z);
  };
  function envelope(ws,d,sign){
    ws.sort((a,b)=>b.M-a.M||b.S-a.S);
    let S=1,e=0,j=0;
    for(const w of ws){
      if(w.S<=S)continue;
      assert.equal(w.S,P[w.e]/2**w.j);
      const weight=sign*(den/(3n**BigInt(d-w.d)*2n**BigInt(w.i)));
      change(w.d-e,j-w.i,weight);
      change(w.d-w.e,w.j-w.i,-weight);
      S=w.S;e=w.e;j=w.j;
    }
  }
  for(const {d,r,ws} of groups.values()){
    const old=[];
    for(let j=1;j<d;j++){
      const g=groups.get(id(j,r%P[j]));
      if(g)old.push(...g.ws);
    }
    envelope(old,d,-1n);envelope([...old,...ws],d,1n);
  }
  const entries=[...jumps].filter(([key,n])=>n!==0n).map(([key,n])=>{
    const [p,q]=key.split(',').map(Number);
    return {key,r:3**p*2**q,weight:Number(n)/Number(den)};
  }).sort((a,b)=>a.r-b.r);
  const B=entries.reduce((s,a)=>s+a.weight*Math.log(a.r),0);
  const g=v=>entries.reduce((s,a)=>s+a.weight*Math.max(0,v-1/a.r),0);
  assert(Math.abs(g(1)-1/6)<1e-12);
  if(k===20)assert(Math.abs(B-.28153395491937283)<1e-12);
  if(k===24)for(const {r,weight} of entries.filter(a=>a.r<2.7)){
    assert(Math.abs(weight-low.get(r))<1e-14);
  }
  console.log({k,B,atoms:entries.length,negative:entries.filter(a=>a.weight<0).length,
    g:[.5,.25,.125].map(g),first:entries.slice(0,6)});
}
// Opposite directions inside [x,3x). Track powers by integer comparison.
function lowAtoms(){
  const events=new Map();
  let A=1n,D=1n,hf=1,hb=1;
  let f=0,b=0;
  function push(r,w,j){
    if(!events.has(r))events.set(r,[0,0]);
    events.get(r)[j]+=w;
  }
  for(let j=1;j<=120;j++){
    hf=Math.max(hf,1.5*Number(A)/Number(D));
    if(4n*D<3n*A)hb=Math.max(hb,4*Number(D)/Number(A));
    if(j===1)hb=2;
    A*=3n;
    while(2n*D<A)D*=2n;
    const df=.5/Number(D);f+=df;push(hf,df,0);
    if(4n*D<3n*A){
      const db=1/(3*Number(A));b+=db;push(hb,db,1);
    }
  }
  let F=.5,B=2/3;
  const m=new Map();
  for(const [r,[u,v]] of [...events].sort((a,b)=>a[0]-b[0])){
    m.set(r,u*B+v*F-u*v);F-=u;B-=v;
  }
  console.log({f,b,left:(.5-f)*(2/3-b),low:[...m].slice(0,9)});
  return m;
}
const low=lowAtoms();
pairs(2**20);
for(const k of [4,8,12,16,20,24])spectrum(k);
