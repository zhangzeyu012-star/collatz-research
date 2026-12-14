'use strict';
const assert=require('node:assert/strict');
// Exact calculations for a finite ternary tree. A path has weight 3^n/2^s.
const depth=9, maxCost=10*depth, unit=1n<<BigInt(maxCost);
const two=s=>1n<<BigInt(s);
const power3=n=>3n**BigInt(n);
const max=(x,y)=>x>y?x:y;
let e=[1n], den=1n, martingaleChecks=0, changes=0;
for(let n=1;n<=6;n++) {
  const P=3**n, ord=2*P/3, scale=two(2*ord)-1n;
  const fresh=[];
  for(let u=0;u<P;u++) {
    let v=u, sum=0n;
    for(let a=1;a<=ord;a++) {
      sum*=4n;
      if(v%3===2) sum+=9n*e[((2*v-1)/3)%e.length];
      v=2*v%P;
    }
    assert.equal(v,u);
    fresh.push(sum);
  }
  for(let i=0;i<e.length;i++) {
    assert.equal(fresh[i]+fresh[i+e.length]+fresh[i+2*e.length],3n*scale*e[i]);
    martingaleChecks++;
  }
  e=fresh; den*=scale;
}
const levels=[{counts:Array.from({length:maxCost+1},(_,i)=>[BigInt(i===0)]),cost:[0]}];
let Kchecks=0, dipChecks=0, maxGap=0;
// Table by total cost, peeling the first halving in the reversed word.
for(let n=1;n<=depth;n++) {
  const P=3**n, old=levels[n-1], counts=[Array(P).fill(0n)];
  const cost=new Uint8Array(P).fill(255), K=Array(P).fill(0n);
  for(let s=1;s<=maxCost;s++) {
    const row=[];
    let j=0;
    while(2*P*2**(j+1)<=3*2**s) j++;
    const inBand=2*P<=3*2**s;
    for(let y=0;y<P;y++) {
      const c=counts[s-1][(2*y)%P]+(y%3===2?old.counts[s-1][((2*y-1)/3)%(P/3)]:0n);
      row.push(c);
      if(c && cost[y]===255) cost[y]=s;
      if(inBand && c) K[y]=max(K[y],c*two(maxCost-j));
    }
    counts.push(row);
  }
  levels.push({counts,cost,K});
  for(let y=0;y<P;y++) {
    if(y%3===0) {assert.equal(cost[y],255);continue;}
    assert(cost[y]<=4*n);
    const oldCost=old.cost[y%(P/3)];
    if(n===6 && 2*P<=3*2**cost[y]) {
      assert(2n*unit*e[y]<=9n*K[y]*den);
    }
    if(n>1 && 2*P<=3*2**cost[y] && 2*(P/3)<=3*2**oldCost) {
      assert(K[y]<=6n*old.K[y%(P/3)]);Kchecks++;
    }
    if(n<=1 || P>=2**cost[y] || P/3<2**oldCost) continue;
    // Lift a witness for the preceding, above-threshold level.
    const path=[];
    let z=y%2?y:y+P,s=oldCost;
    for(let h=n-1;h>=1;h--) {
      let a=1;
      while(a<=s) {
        const next=(2**a*z-1)/3;
        if(Number.isInteger(next) && levels[h-1].counts[s-a][next%(3**(h-1))]) break;
        a++;
      }
      assert(a<=s);z=(2**a*z-1)/3;s-=a;path.push(a);
    }
    assert.equal(s,0);
    if(z%3===0) {z=4*z+1; path[path.length-1]+=2;changes++;}
    const a=z%3===2?1:2;
    path.push(a);z=(2**a*z-1)/3;
    let total=path.reduce((v,w)=>v+w,0);
    assert(power3(n)<two(total));
    // Change each new trit of the target to make the next exponent 1 possible.
    let root=BigInt(y%2?y:y+P), pos=BigInt(z), gap=0;
    while(power3(n+gap)<two(total)) {
      assert(gap<5);
      let t=0n;
      while((pos+2n*t*two(total))%3n!==2n)t++;
      assert(t<=2n);
      root+=2n*t*power3(n+gap);
      pos=(2n*(pos+2n*t*two(total))-1n)/3n;
      path.push(1);gap++;total++;
    }
    assert.equal(root%power3(n),BigInt(y));
    for(const v of path.reverse()) {
      const u=3n*pos+1n;
      assert.equal(u&-u,two(v));pos=u/two(v);
    }
    assert.equal(pos,root);
    dipChecks++;maxGap=Math.max(maxGap,gap);
  }
}
console.log({martingaleChecks,Kchecks,dipChecks,changes,maxGap});
// Independent scaled tests by minimisation over all three trit extensions.
// For tau=1/(8*sqrt(N)), determine levels by comparing squares.
let scaled=0, reachable=0, bounded=0;
for(const N of [2,4,7,16,25,40]) {
  const threshold=64*N;
  const ge=(depth,val)=>threshold*9**depth>=4**val;
  const hit=(n,y)=>ge(n,levels[n].cost[y]);
  let possible=[];
  for(let n=depth;n>=1;n--) {
    const P=3**n, newGap=new Uint8Array(P).fill(255);
    for(let y=1;y<P;y+=3) {
      if(hit(n,y))newGap[y]=0;
      else if(n<depth) {
        newGap[y]=Math.min(255,1+Math.min(possible[y],possible[y+P],possible[y+2*P]));
      }
      if(n>=2 && n+5<=depth && !hit(n,y) && hit(n-1,y%(P/3))) {
        assert(newGap[y]<=5);
        scaled++;
      }
    }
    possible=newGap;
  }
  for(let y=1;y<3**depth;y+=3) {
    let peaks=0,ok=true;
    for(let n=1;n<=depth;n++) {
      const s=levels[n].cost[y%(3**n)];
      if(100*9**n>81*4**s)ok=false;
      if(ge(n,s))peaks++;
    }
    if(ok) {bounded++;if(peaks>=N)reachable++;}
  }
}
console.log({scaled,reachable,bounded});
// Separate finite count. The weight of odd x counts all its doublings <=X.
const X=2**21, min=new Uint32Array(X+1), count=new Uint32Array(X+1);
const next=new Float64Array(X+1);
function oddStep(z) {
  let v=3*z+1;
  assert(Number.isSafeInteger(v));
  while(v%2===0) v/=2;
  return v;
}
for(let x=1;x<=X;x+=2) next[x]=oddStep(x);
for(let x=1;x<=X;x+=2) {
  let mass=1;
  while(x*2**mass<=X) mass++;
  let z=x, steps=0;
  for(;;) {
    if(z<=X) {count[z]+=mass;if(!min[z])min[z]=x;}
    if(z===1) break;
    z=z<=X?next[z]:oddStep(z);
    assert(++steps<2000);
  }
}
assert.equal(count[1],X);
for(let d=10;d<=19;d++) {
  let y=2**d+1;
  for(let z=y;z<2**(d+1);z+=2) {
    if(count[z]*min[z]>count[y]*min[y])y=z;
  }
  console.log({X,y,m:min[y],count:count[y],ratio:count[y]*min[y]/X});
}
