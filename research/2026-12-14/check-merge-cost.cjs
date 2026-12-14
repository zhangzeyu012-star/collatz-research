'use strict';
const assert = require('node:assert/strict');
const T = x=> x%2 ? (3*x+1)/2 : x/2;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}

// Each reached vertex is x+j*d when the root is n+j*stride.
// Only use representatives n>12^s. On a path of length <=s the
// intercept is at most (2^s-1)/2 in absolute value, and the slope
// denominator divides 6^s, even when the path goes in both directions.
function testClass(n,stride,s,upperOnly=false) {
  function side(x,d){
    const seen=new Set([x]),queue=[[x,d]];
    for(let i=0;i<queue.length && seen.size<s;i++){
      const [z,u]=queue[i];
      function visit(w,v){
        if (w>0 && w<n && !seen.has(w)) {
          seen.add(w);queue.push([w,v]);
        }
      }
      visit(2*z,2*u);
      if(seen.size>=s) break;
      if (u%2) return 2;
      visit(T(z),z%2?3*u/2:u/2);
      if(seen.size>=s) break;
      if (u%3) return 3;
      if(z%3===2) visit((2*z-1)/3,2*u/3);
    }
    return seen.size>=s ? 1 : 0;
  }
  const a=side((2*n-1)/3,2*stride/3);
  return a===1 && !upperOnly ? side(n/2,stride/2) : a;
}
function local(s,upperOnly=false){
  const D=6**s;
  assert(Number.isSafeInteger(4*(12**s+D)));
  function count(r,m){
    assert.equal(D%m,0);
    const t=testClass(12**s+r,m,s,upperOnly);
    if (t<=1) return t*(D/m);
    let v=0;
    for(let j=0;j<t;j++) v+=count(r+m*j,m*t);
    return v;
  }
  const num=upperOnly?count(2,3):count(2,6);
  const g=gcd(num,D);
  return [num/g,D/g];
}
const fractions=[];
let partial=0;
let lowNum=0n,upperNum=0n,den=1n;
for(let s=1;s<=14;s++){
  const [a,b]=local(s);
  const [c,d]=local(s,true);
  den*=6n;
  lowNum=6n*lowNum+BigInt(a)*(den/BigInt(b));
  upperNum=6n*upperNum+BigInt(c)*(den/BigInt(d));
  assert(a/b<=c/d/2);
  fractions[s]=[a,b];partial+=a/b;
  if(s>1) assert(a/b<=fractions[s-1][0]/fractions[s-1][1]);
  console.log('s',s,'r',a+'/'+b,'partial mean',partial);
}
// B=Pr(H=1) and R=E[1/H] are bounded in check-linear-components.cjs.
const Bmin=2863153965300013752n,Bmax=Bmin+2n;
const Rmin=5929826001101895998n,Rmax=Rmin+2n;
// Bmin is scaled by 10^19. Compute the lower and upper endpoints as rationals.
const unit=10n**19n;
const lower=lowNum*Bmax*unit+Bmin*((Rmin-Bmax)*den-Bmax*upperNum);
const upper=2n*Bmin*lowNum+(Rmax-Bmin)*den-Bmin*upperNum;
console.log('mean bounds x10^9',String(10n**9n*lower/(den*Bmax*unit)),
            String(10n**9n*upper/(2n*den*Bmin)+1n));
assert.deepEqual(fractions[1],[1,6]);

// Construct every G_n in insertion order. Independent full-period
// comparison for s<=7 and a check of the two charging rules.
const limit=2**22;
const parent=new Int32Array(limit+1),size=new Int32Array(limit+1);
const label=new Int32Array(limit+1),dead=new Uint8Array(limit+1);
const mass=new Float64Array(limit+1),charged=new Float64Array(limit+1);
const thresholds=Array.from({length:15},()=>0);
const band=64,F=1024;
function root(a){
  while(parent[a]!==a){parent[a]=parent[parent[a]];a=parent[a];}
  return a;
}
function join(a,b){
  a=root(a); b=root(b);
  if(a===b)return;
  if(size[a]<size[b])[a,b]=[b,a];
  parent[b]=a;
  size[a]+=size[b];label[a]=Math.min(label[a],label[b]);
  mass[a]+=mass[b];charged[a]+=charged[b];
}
let total=0,merges=0,cycles=0,largest=0,marked=0,spent=0,ratio=Infinity;
for(let n=1;n<=limit;n++){
  parent[n]=n;size[n]=1;label[n]=n;
  const a=n%3===2?root((2*n-1)/3):0,b=n%2?0:root(n/2);
  if(a&&b){
    const k=Math.min(size[a],size[b]);
    for(let s=1;s<=7;s++) if(n>6**s && n<=2*6**s && k>=s) thresholds[s]++;
    if(a===b) cycles++;
    else {
      const m=Math.max(label[a],label[b]);
      assert(!dead[m] && m<n);dead[m]=1;
      total+=k;merges++;largest=Math.max(largest,k);
      ratio=Math.min(ratio,k*m/n);
      if(k>=band && k<2*band && m>F){
        const pay=label[a]<=F?b:label[b]<=F?a:size[a]<size[b]?a:b;
        assert.equal(mass[pay],size[pay]);
        charged[pay]+=k;spent+=k;
      }
    }
  }
  if(a)join(n,a);if(b)join(n,b);
  const c=root(n);
  if(label[c]>F && size[c]>=band){
    marked+=size[c]-mass[c];mass[c]=size[c];
  }
  assert(charged[c]<=2*mass[c]);
  if(n>=4096 && !(n&(n-1))) {
    assert.equal(merges+cycles,Math.floor((n+4)/6));
    console.log('N',n,'sum',total,'mean',total/n,'max',largest,'min km/n',ratio);
  }
}
for(let s=1;s<=7;s++){
  const [a,b]=fractions[s];
  assert.equal(thresholds[s],a*(6**s/b));
}
console.log('complete period counts',thresholds.slice(1,8),'marked',marked,'spent',spent);
assert(spent<=2*marked);

// Independent exact comparison with all positive compositions of v into l
// pieces. The last r letters are read from the end, checking even lengths.
function binom(n,k){
  if(k<0||k>n)return 0n;
  let v=1n;
  for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);
  return v;
}
function good(l,v,r,D){
  let a=Array(v+1).fill(0n);a[0]=1n;
  for(let j=1;j<=r;j++){
    let sum=0n;
    const b=Array(v+1).fill(0n);
    for(let c=1;c<=v;c++){
      sum+=a[c-1];
      if(j%2 || 3n**BigInt(j)<=D*2n**BigInt(c)) b[c]=sum;
    }
    a=b;
  }
  return a.reduce((z,w,c)=>z+w*binom(v-c-1,l-r-1),0n);
}
for(const l of [20,80,200,400]){
  let worst=1;
  for(let v=19*l/10;v<=21*l/10;v++){
    const r=l/10,all=binom(v-1,l-1);
    const pass=good(l,v,r,8n);
    assert(2n*pass>=all && pass<=all);
    worst=Math.min(worst,Number(pass*10n**9n/all)/1e9);
  }
  console.log('compositions',l,'D=8 pass fraction rounded down',worst);
}
