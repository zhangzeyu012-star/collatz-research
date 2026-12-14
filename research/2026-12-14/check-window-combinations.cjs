// Check the combinatorial product against an integer recursion on all
// phases of several bands. Independently lift selected words to positive
// integer orbits and test them step by step.
'use strict';
const assert=require('node:assert/strict');
const two=k=>1n<<BigInt(k);
const three=k=>3n**BigInt(k);
const ratios=[[31n,10n],[3239n,1000n],[4n,1n],[9n,2n],[5n,1n],[574n,100n],[599n,100n]];
function options(i,a,b,r,s){
  const lo=b*two(i),hi=r*lo,out=[];
  for(let j=0;j<=i+1;j++){
    const p=a*three(j);
    if(p>=lo && p*s<=hi)out.push(j);
  }
  return out;
}
function test(r,s){
  const k=40, phases=[[r,3n*s],[3n,1n]];
  for(let i=1;i<=k;i++)for(let j=0;j<=i+1;j++){
    for(const [a,b] of [[two(i),three(j)],[r*two(i),s*three(j)]]){
      if(a*3n*s>b*r&&a<3n*b)phases.push([a,b]);
    }
  }
  phases.sort(([a,b],[c,d])=>a*d<b*c?-1:a*d===b*c?0:1);
  let runs=0;
  for(let m=1;m<phases.length;m++){
    const [a,b]=phases[m-1],[c,d]=phases[m];
    if(a*d===b*c)continue;
    const points=[[a+c,b+d]];
    if(c<3n*d)points.push([c,d]);
    for(const [x,y] of points){
      assert.deepEqual(options(0,x,y,r,s),[0]);
      let dp=new Map([[0,1n]]),V=0,J=0,pair=false;
      for(let i=1;i<=k;i++){
        const choices=options(i,x,y,r,s);
        assert(choices.length===1||choices.length===2);
        const current=choices.length===2;
        if(current){V++;if(pair)J++;}
        pair=current;
        const nd=new Map();
        for(const j of choices)nd.set(j,(dp.get(j)||0n)+(dp.get(j-1)||0n));
        dp=nd;
        const sum=[...dp.values()].reduce((e,f)=>e+f,0n);
        assert.equal(sum,two(V-2*J)*three(J));runs++;
      }
    }
  }
  console.log({ratio:Number(r)/Number(s),runs});
}
// In a narrower model band [1,5.7] use initial ratio 21/10;
// realize the words in the wider band [1,5.74] on the scale X.
function lift(){
  const k=32,X=two(k)*1024n;
  const steps=Array.from({length:k+1},(_,i)=>options(i,21n,10n,57n,10n));
  let total=0,ids=new Set();
  function visit(i,d,x,y,H){
    if(i===k){
      const z=x+two(k)*2154n;
      assert(!ids.has(z));ids.add(z);
      let t=z;
      for(let j=0;j<=k;j++){
        assert(t>=X&&100n*t<=574n*X);
        if(j===k)assert.equal(t,y+2154n*H);
        t=t%2n?(3n*t+1n)/2n:t/2n;
      }
      total++;return;
    }
    for(let u=0;u<=1;u++){
      if(!steps[i+1].includes(d+u))continue;
      const b=BigInt(u),lift=(y+b)%2n;
      const h=u?3n:1n;
      visit(i+1,d+u,x+lift*two(i),((y+H*lift)*h+b)/2n,H*h);
    }
  }
  visit(0,0,0n,0n,1n);
  console.log({X:String(X),k,total});
}
for(const [r,s] of ratios)test(r,s);
lift();
