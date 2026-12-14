'use strict';
const assert=require('node:assert/strict');
const pow2=k=>1n<<BigInt(k),pow3=k=>3n**BigInt(k);
// E_i and L_i. E_i has one common integer denominator on each level.
const layers=[{en:[1n],ed:1n,cost:[0]}];
let trits=0,capChecks=0;
for(let i=1;i<=8;i++){
  const prev=layers[i-1],d=prev.en.length,n=3*d,period=2*d;
  const f=pow2(2*period)-1n,ed=prev.ed*f;
  const en=Array(n).fill(0n),cost=Array(n).fill(Infinity);
  const half=z=>z%2?(z+n)/2:z/2,child=z=>((2*z-1)/3)%d;
  const odd=z=>z%3===2?9n*prev.en[child(z)]:0n;
  let z=1,num=0n,s=Infinity;
  for(let j=0;j<period;j++){
    z=half(z);num+=odd(z)<<BigInt(2*j);
    s=Math.min(s,z%3===2?prev.cost[child(z)]:Infinity)+1;
  }
  assert.equal(z,1);en[1]=num;cost[1]=s;
  for(let j=0;j<period;j++){
    z=half(z);
    num+=odd(z)*f;assert.equal(num%4n,0n);num/=4n;
    s=Math.min(s,z%3===2?prev.cost[child(z)]:Infinity)+1;
    if(z===1){assert.equal(num,en[1]);assert.equal(cost[1],s);}
    en[z]=num;cost[z]=s;
    if(s!==Infinity){assert(s<=4*i);assert(num*pow2(2*s)>=pow3(2*i)*ed);}
  }
  for(let j=0;j<d;j++){
    const sum=en[j]+en[j+d]+en[j+2*d];
    assert.equal(sum,3n*f*prev.en[j]);trits++;
  }
  layers.push({en,ed,cost});
}
function above(i,z,t4){
  const c=layers[i].cost[z%3**i];
  return Number.isFinite(c)&&4n*pow3(i)>BigInt(t4)*pow2(c);
}
for(const t4 of [4,5,6,7,8,10,12,16,24,32]){
  let p=0,stopped=0n,crossings=0,eligible=0;
  const full=layers[8].ed;
  for(let z=0;z<3**8;z++){
    let j=1;while(j<=8&&!above(j,z,t4))j++;
    if(j>8)continue;
    const {en,ed}=layers[j],num=en[z%3**j];
    assert(8n*pow3(j)<=3n*BigInt(t4)*pow2(layers[j].cost[z%3**j]));
    p++;stopped+=num*(full/ed);
    if(z>=3**j)continue;
    crossings++;
    // Check a conditional maximal inequality on every first-crossing cylinder.
    let bad=0;
    for(let y=z;y<3**8;y+=3**j){
      for(let k=j+1;k<=8;k++)if(above(k,y,4*t4)){bad++;break;}
    }
    assert(BigInt(bad*t4*t4)*ed<=num*pow3(8-j));capChecks++;
    if(4n*num<=BigInt(t4*t4)*ed){
      eligible++;
      assert(4*bad<=3**(8-j));
    }
  }
  assert(stopped<=full*pow3(8));assert(p*t4*t4<=16*3**8);
  console.log('t, hits, cylinders, eligible:',t4/4,p,crossings,eligible);
}
console.log({trits,capChecks});

// Independent tests of the reset and side-branch extraction.
// Paths are inverse cost words. Lift their endpoints by one trit at a time.
function replay(y,path){
  for(const a of path){
    const num=y*pow2(a)-1n;assert.equal(num%3n,0n);y=num/3n;
    assert(y>0n&&y%2n===1n);
  }
  return y;
}
function extend(y,path,a){
  const z=replay(y,path),s=path.reduce((x,r)=>x+r,0);
  for(let h=0n;h<3n;h++)if(((z+2n*h*pow2(s))*pow2(a)-1n)%3n===0n)
    return y+2n*h*pow3(path.length);
  assert.fail('no legal lift');
}
let resets=0,adjusted=0,sides=0,maxGap=0;
for(let i=1;i<=6;i++)for(let r=1;r<3**i;r++){
  if(r%3===0)continue;
  let y=BigInt(r%2?r:r+3**i),path=[],z=y,remaining=layers[i].cost[r];
  for(let j=i;j>=1;j--){
    for(let a=1;a<=remaining;a++){
      const num=z*pow2(a)-1n;if(num%3n)continue;
      const child=num/3n;
      if(layers[j-1].cost[Number(child%pow3(j-1))]!==remaining-a)continue;
      z=child;path.push(a);remaining-=a;break;
    }
  }
  assert.equal(path.length,i);assert.equal(remaining,0);
  const originalCost=layers[i].cost[r];
  for(let h=0n;h<3n;h++){
    let Y=y+2n*h*pow3(i),w=path.slice();
    if(replay(Y,w)%3n===0n){w[i-1]+=2;adjusted++;}
    w.push(replay(Y,w)%3n===2n?1:2);
    let gap=0;
    while(pow3(w.length)*pow2(originalCost)<pow3(i)*pow2(w.reduce((x,a)=>x+a,0))){
      Y=extend(Y,w,1);w.push(1);gap++;assert(gap<=5);
    }
    maxGap=Math.max(maxGap,gap);resets++;
    replay(Y,w);
    // Path's original parent and a fresh side branch that leaves that path.
    const v=w.slice(0,i-1),parent=replay(Y,v);
    const avail=[];
    for(let a=1;a<=6;a++){
      const num=parent*pow2(a)-1n;
      if(num%3n===0n&&num%9n!==0n)avail.push(a);
    }
    assert.equal(avail.length,2);
    const b=avail.find(a=>a!==w[i-1]);assert(b);
    const child=replay(Y,v.concat(b));assert(child%3n!==0n);
    assert(32n*pow2(originalCost)>=pow2(v.reduce((x,a)=>x+a,0)+b));
    sides++;
  }
}
console.log({resets,adjusted,maxGap,sides});

// Numeric slack checks only, separate from the exact tree calculations.
const {log,log2,sqrt}=Math;
const entropy=p=>-p*log2(p)-(1-p)*log2(1-p);
const rate=-log(sqrt(3)/(2**1.5-1))/log(3);
assert(entropy(1/log2(3))<.95);
assert(.967/(1.0001*log2(3))>.609&&entropy(.609)<.966);
assert(.98/log2(3)>.618&&entropy(.618)<.960);
assert(.98*(rate-.01/log(3))>.038);
assert(.7*rate-.0318/2>.018);
assert(.98*1.005<=.9849);
assert(2*.0318+6e-5*log(3)<.06374);
assert(1.04*.0318+6e-5*log(3)<.04);
assert(1-2*.0318-6e-5*log(3)>.93633);
console.log('window slack checks passed');

// Binary part of the selection in 高倍率目标在首次下降前的命中概率, section 3.
let residuesChecked=0,selectedTotal=0;
for(let len=5;len<=12;len++){
  const words=new Set();
  let selected=0;
  for(let r=1;r<2**len;r+=2){
    let x=2**24+r, word='', pow3=1, safe=true;
    for(let j=1;j<=len;j++){
      const bit=x%2;
      word+=bit;
      if(j>5&&bit)pow3*=3;
      if(j>5&&pow3>3*2**(j-5))safe=false;
      x=bit?(3*x+1)/2:x/2;
      if(j>=5&&word.startsWith('10000')&&safe)assert(x<2**24);
    }
    assert(!words.has(word));words.add(word);
    if(!word.startsWith('10000'))continue;
    residuesChecked++;
    if(safe)selected++;
  }
  assert(3*selected>=2*2**(len-5));
  selectedTotal+=selected;
}
assert(.93626-.9681*(1-1e-5)<-.03182);
assert(2*.9681-1<.936252);
console.log({residuesChecked,selectedTotal});
