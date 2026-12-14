'use strict';
// Rational certificate for the probability budget; first-peak minimization
// and independent congruence checks for the ordinary shortcut map.
const assert=require('node:assert/strict');
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function Q(a,b=1n){
  assert(a>=0n&&b>0n);let g=gcd(a,b);return [a/g,b/g];
}
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>Q(a*c,b*d);
const lt=([a,b],[c,d])=>a*d<b*c;
const num=([a,b])=>Number(a)/Number(b);
const r=1023n;
const moments=[Q(1n)];
for(let k=1n;k<=8n;k++){
  let sum=Q(0n),bc=1n;
  for(let j=0n;j<k;j++){
    sum=add(sum,mul(Q(bc*2n**j),moments[Number(j)]));
    bc=bc*(k-j)/(j+1n);
  }
  const den=1024n*3n**k-r*2n**k-6n**k;
  assert(den>0n);
  moments.push(mul(sum,Q(3n**k,den)));
}
assert.deepEqual(moments[1],Q(1n,340n));
const neg=mul(moments[8],Q(3n*r,256n*(3n**8n-3n*r)));
let short=Q(0n);
for(let d=1n;d<=16n;d++){
  let j=0n;
  while(4n*3n**(j+1n)<=5n*2n**d)j++;
  const mult=add(Q(1n),Q(3n**d,5n*2n**d));
  short=add(short,mul(mult,Q(r**j,512n**d)));
}
assert(11n**3n>r&&102n**3n>r**2n);
short=add(short,Q(66n*153n**17n,5n*512n**16n*(512n-153n)));
short=mul(short,Q(r,r-1n));
const bad=add(add(mul(Q(6n),moments[1]),neg),add(Q(1n,r-1n),short));
assert(lt(bad,Q(45n,1000n)));
console.log({m8:num(moments[8]),negative:num(neg),short:num(short),bad:num(bad)});
// First crossing candidates. End at the first even point of the terminal rise.
function step(x){return x%2n?(3n*x+1n)/2n:x/2n}
let paths=0,hits=0,checked=0;
for(let l=1n;l<=13n;l++){
  const Y=3n**l-1n;
  let best=null;
  for(let start=1n;start<2n**l;start++){
    let x=start,n=0n,d=0n;
    const seen=new Set();paths++;
    while((x<Y||x%2n)&&!seen.has(x)){
      seen.add(x);d+=x%2n;n++;x=step(x);
    }
    if(x<Y)continue;
    hits++;
    const J=Q((x+2n)*2n**n,3n**d);
    // Check against every threshold hit on a longer section of this orbit.
    let t=start,ones=0n;
    for(let i=0n;i<=n+150n;i++){
      if(t>=Y){assert(!lt(Q((t+2n)*2n**i,3n**ones),J));checked++}
      ones+=t%2n;t=step(t);
    }
    if(best===null||lt(J,best.J))best={start,n,x,d,J};
  }
  assert(best&&best.n>=l);
  assert(!lt(Q((Y+2n)*2n**l,3n**l),best.J));
  console.log(String(l),String(Y),String(best.start),String(best.n),String(best.x),num(best.J));
}
// Check compatible endpoint classes of equal-length T words.
const pow3=Array.from({length:15},(_,i)=>3n**BigInt(i));
function inv2(n,m){return ((m+1n)/2n)**BigInt(n)%m}
let terms=0,compat=0,continued=0;
for(let n=0;n<=10;n++){
  const table=[],seen=new Map();
  for(let mask=0;mask<(1<<n);mask++){
    let b=0,c=0n,D=0n;
    for(let i=0;i<n;i++){
      if((mask>>i)&1){c=3n*c+2n**BigInt(i);b++;D*=3n}
      else D+=2n**BigInt(i);
    }
    assert.equal(D,c+2n**BigInt(n)-pow3[b]);
    const y=c*inv2(n,pow3[b])%pow3[b];
    const key=b+','+y;
    if(!seen.has(key))seen.set(key,new Set());
    assert(!seen.get(key).has(D));seen.get(key).add(D);
    table.push({b,c,D,y});terms++;
  }
  for(const w of table)for(const u of table){
    const m=pow3[Math.min(w.b,u.b)];
    if((w.y-u.y)%m!==0n)continue;
    compat++;
    for(const a of [0n,1n]){
      const wc=(a?3n:1n)*w.c+a*2n**BigInt(n);
      const uc=(a?3n:1n)*u.c+a*2n**BigInt(n);
      assert.equal((wc-uc)%((a?3n:1n)*m),0n);continued++;
    }
    if(u.b>w.b)continue;
    const z=(pow3[w.b]*7n+w.c-u.c)/pow3[u.b];
    assert.equal((pow3[w.b]*7n+w.c-u.c)%pow3[u.b],0n);
    assert.equal((z+1n)*pow3[u.b],pow3[w.b]*8n+w.D-u.D);
  }
}
console.log({paths,hits,checked,terms,compat,continued});
