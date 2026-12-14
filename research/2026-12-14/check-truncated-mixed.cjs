'use strict';
const assert = require('node:assert/strict');
const {log, floor, ceil, max, abs, sqrt, hypot, PI, cos, sin} = Math;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pow(a,n,m){let r=1n;for(;n;n>>=1,a=a*a%m)if(n&1)r=r*a%m;return r}
function signed(x,m){x=(x%m+m)%m;return x*2n>m?x-m:x}
const metrics={strips:0,black:0,classes:0,near:0,filled:0};
// Use rectangular windows. The top left join of any two points stays in the window.
for(const p of [0,5,13,20]) for(const R of [5,35,10007,100000007]) {
  const m=3n**BigInt(p)*BigInt(R),two=(m+1n)/2n;
  for(const E of [1000n,10000000000n])for(const a of [1n,2n**37n,2n**64n*11n,2n**70n*13n]){
    if(gcd(m,a)!==1n)continue;
    ++metrics.strips;
    const W=38,H=108, phase=[], key=[], families=new Map();
    const L=log(Number(E))/10;
    for(let j=1;j<=W;j++){
      phase[j]=[];key[j]=[];
      let z=a*pow(9n,j-1,m)%m;
      for(let l=1;l<=H;l++,z=z*two%m) {
        const b=signed(z,m);
        phase[j][l]=b;
        assert(b!==0n);
        assert((b<0n?-b:b)*BigInt(R)*3n**BigInt(max(p-2*j+2,0))>=m);
        if((b<0n?-b:b)*E>m) continue;
        const c=9n**BigInt(W-j)*2n**BigInt(l)*b;
        key[j][l]=c;
        if(!families.has(c))families.set(c,[]);
        families.get(c).push([j,l]); ++metrics.black;
      }
    }
    for(const [c,points] of families){
      ++metrics.classes;
      const j0=Math.min(...points.map(v=>v[0])),l0=max(...points.map(v=>v[1]));
      assert.equal(key[j0][l0],c);
      let count=0;
      const b=phase[j0][l0],s=log(Number(m)/(Number(E)*abs(Number(b))));
      assert(j0+s/log(9)<=max(j0,1+p/2)+log(R)/log(9)+1e-10);
      for(let j=j0;j<=W;j++)for(let l=1;l<=l0;l++){
        const b1=b*9n**BigInt(j-j0)*2n**BigInt(l0-l);
        if((b1<0n?-b1:b1)*E<=m){
          assert.equal(phase[j][l],b1);assert.equal(key[j][l],c);
          count++;metrics.filled++;
        }
      }
      assert.equal(count,points.length);
      for(const [j,l] of points)for(let u=max(1,j-floor(L));u<=Math.min(W,j+floor(L));u++)
        for(let v=max(1,l-floor(L));v<=Math.min(H,l+floor(L));v++)
          if((j!==u||l!==v)&&hypot(u-j,v-l)<=L&&key[u][v]!=null){
            assert.equal(key[u][v],c);++metrics.near;
          }
    }
  }
}
console.log(metrics);
const pair={words:0,groups:0,extra:0,error:0};
const e=(z,m)=>[cos(2*PI*Number(z%m)/Number(m)),sin(2*PI*Number(z%m)/Number(m))];
function mul([a,b],[c,d]){return [a*c-b*d,a*d+b*c]}
function add([a,b],[c,d]){return [a+c,b+d]}
for (const [r,p,R] of [[5,0,35],[6,3,55],[7,9,7],[8,10,1],[9,12,11]]){
  const m=3n**BigInt(p)*BigInt(R), two=(m+1n)/2n, buckets=new Map();
  function dfs(w,s,z) {
    if(w.length===r){
      const B=[];
      for(let j=0;j<r;j+=2) B.push(w[j]+(w[j+1]||0));
      const key=B.join(',');
      if(!buckets.has(key))buckets.set(key,{B,sum:[0,0],count:0});
      const b=buckets.get(key);
      b.sum=add(b.sum,e(z,m));b.count++;pair.words++;
      // Integer numerator shifted by a prescribed suffix and terminal residue.
      const a=3n**BigInt(r),suffix=[2,1,4];
      let z2=z,cost=s;
      for(let j=0;j<suffix.length;j++){
        cost+=suffix[j]; z2=(z2+3n**BigInt(r+j)*pow(two,cost,m))%m;
      }
      let z3=0n,k=0;
      for(let j=0;j<suffix.length;j++){
        k+=suffix[j];z3=(z3+3n**BigInt(j)*pow(two,k,m))%m;
      }
      const u=17n;
      const root=(z+a*pow(two,s,m)*z3+27n*a*pow(two,cost,m)*u)%m;
      assert.equal(root,(z2+27n*a*pow(two,cost,m)*u)%m);
      let x=u;
      for(const v of [...w,...suffix].reverse())x=(3n*x+1n)*pow(two,v,m)%m;
      assert.equal(x,root);pair.extra++;
      return;
    }
    for(let v=1;s+v+r-w.length-1<=17;v++)
      dfs(w.concat(v),s+v,(z+3n**BigInt(w.length)*pow(two,s+v,m))%m);
  }
  dfs([],0,0n);
  for(const {B,sum,count} of buckets.values()) {
    let cost=0,s=[1,0],n=1;
    for(let j=0;2*j+1<r;j++){
      cost+=B[j];let f=[0,0];
      for(let a=1;a<B[j];a++)f=add(f,e(9n**BigInt(j)*pow(two,cost,m)*(2n**BigInt(a)+3n),m));
      s=mul(s,f);n*=B[j]-1;
    }
    if(r%2)s=mul(s,e(3n**BigInt(r-1)*pow(two,cost+B.at(-1),m),m));
    assert.equal(n,count);
    pair.error=max(pair.error,hypot(sum[0]-s[0],sum[1]-s[1])/n);pair.groups++;
  }
}
assert(pair.error<1e-11);console.log(pair);
// Exact finite sparsity and continued extension checks, including non-squarefree divisors.
const sieve={starts:0,passed:0,factors:0,stages:0,bonf:0};
const primes=[2,3,5,7,11,13,17,19];
function factors(n){const a=[];for(let p=2;p*p<=n;p++)while(n%p===0){a.push(p);n/=p}if(n>1)a.push(n);return a}
for(const [M,q] of [[15,3],[16,5],[19,6],[20,9]]){
  const X=2**M,U=2**(q+1),masks=Array(1<<primes.length).fill(0),I=[0,1,q];
  const A=I.map(i=>2**(q+1-i)*3**i);
  for(let n=X/U+1;n<=2*X/U;n++){
    const x=U*n-1;sieve.starts++;
    let y=x;
    for(let i=0;i<=q;i++){
      assert.equal(y,2**(q+1-i)*3**i*n-1);assert.equal(y%2,1);
      y=(3*y+1)/2;sieve.stages++;
    }
    let bad=0;
    primes.forEach((p,j)=>{if(A.some(a=>(a*n-1)%p===0))bad|=1<<j});
    for(let sub=bad;;sub=(sub-1)&bad){masks[sub]++;if(!sub)break}
    if(!bad){
      sieve.passed++;
      for(const a of A){
        const F=factors(a*n-1),d=F.slice(0,floor(F.length/2)).reduce((u,v)=>u*v,1);
        assert(F[0]>19&&d*d<=a*n-1&&gcd(d,a)===1&&(a*n-1)%d===0);
        sieve.factors++;
      }
    }
  }
  const by=Array(primes.length+1).fill(0);
  for(let mask=0;mask<masks.length;mask++)by[mask.toString(2).split('1').length-1]+=masks[mask];
  const total=by.reduce((s,u,j)=>s+(j%2?-u:u),0);
  let part=0;
  by.forEach((u,j)=>{part+=j%2?-u:u;assert(j%2?part<=total:part>=total);sieve.bonf++});
  assert.equal(total,Array.from({length:X/U},(_,i)=>X/U+1+i).filter(n=>primes.every(p=>A.every(a=>(a*n-1)%p))).length);
}
console.log(sieve);

const extra={cutoffs:0,classes:0,trajectories:0,critical:0,success:0};
function T(x){return x%2===0?x/2:(3*x+1)/2}
function first(x,steps){for(let i=0;i<=steps;i++){if(x===1)return i;x=T(x);assert(Number.isSafeInteger(x))}return Infinity}
for(let M=5;M<=108;M++)for(let q=1;q<M;q++){
  const X=1n<<BigInt(M),L=log(2)*M,b=log(3),k=log(2)-b/2;
  const t=floor((L+(q+1)*b/2)/k);
  const ok=j=>2n**BigInt(2*j)<=3n**BigInt(j+q+1)*X*X;
  assert(ok(t)&&!ok(t+1));extra.cutoffs++;
}
for(const [M,q] of [[15,3],[16,5],[19,6],[20,9]]){
  const X=2**M,U=2**(q+1),Y=X*1.5**(q+1),A=3**(q+1),K=floor(log(Y)/2);
  const t=floor((log(X)+(q+1)*log(3)/2)/(log(2)-log(3)/2));
  for(let n=X/U+1;n<=2*X/U;n++){
    const x=U*n-1,a=A*n-1;
    let u=x,v=a;
    for(let i=0;i<=q;i++){assert(u%2===1);u=T(u)}
    assert.equal(u,a);
    for(let i=0;i<K;i++){assert(u>1);u=T(u);v=T(v)}
    assert.equal(u,v);extra.trajectories++;
    const r=first(x,t);
    assert.equal(r,q+1+K+first(u,t-q-1-K));
    if([U,A].every(c=>primes.every(p=>(c*n-1)%p))){
      extra.critical++;if(r<=t)extra.success++;
    }
  }
  for(const d of [1,3,5,7,9,25,35,55,77]){
    const counts=Array(d).fill(0),ref=Array(d).fill(0);
    for(let n=X/U+1;n<=2*X/U;n++)counts[n%d]++;
    for(let n=ceil((Y+1)/A);n<(2*Y+1)/A;n++){
      const a=A*n-1;assert(a>=Y&&a<2*Y);
      const c=n%d;assert.equal((a+1)%(A*d),A*c);ref[c]++;
    }
    for(let i=0;i<d;i++){assert(abs(counts[i]-ref[i])<=1);extra.classes++}
  }
}
console.log(extra);
// Test conditional propagation away from the origin for finite, nonempty inverse families.
const sec={cases:0,extensions:0,strict:0,full:0};
function mass(x,h){
  if(!h)return 1;
  if(x%3===0)return 0;
  const m=3**(h-1),period=2*m;
  let total=0;
  for(let j=1;j<=period;j++){
    const y=2**j*x-1;
    if(y%3===0)total+=3*2**(-j)*mass((y/3)%m,h-1);
  }
  return total/(1-2**(-period));
}
for(let h=1;h<=3;h++){
  const m=3**h,D=Array.from({length:m},(_,i)=>mass(i,h));
  assert(abs(D.reduce((a,b)=>a+b)/m-1)<1e-12);
  for(const z of [55,101,157,227,305,373,511,899,1501,2011]) for(let l=2;l<=5;l++){
    let d=0,e=0,f=0,brute=0;
    function enumerate(x,j,M){
      if(j===l){
        if(x<=z||M*m>1)return;
        const value=D[x%m];
        d+=M;e+=M*value;f+=M*value*value;
        function extend(y,k,w){
          if(k===0){brute+=w;sec.extensions++;return}
          for(let a=1;a<=6;a++)if((2**a*y-1)%3===0)extend((2**a*y-1)/3,k-1,3*w/2**a);
        }
        extend(x, h,M);
        return;
      }
      for(let a=1;a<=6;a++)if((2**a*x-1)%3===0)enumerate((2**a*x-1)/3,j+1,3*M/2**a);
    }
    enumerate(z,0,1);if(!d)continue;
    assert(brute<=e+1e-10&&e*e<=d*f+1e-10);sec.cases++;
    if(brute>0)sec.full++;
    if(e*e<d*f-1e-10)sec.strict++;
  }
}
console.log(sec);

// Support obstruction. All comparisons with the counting envelope use integer strides.
const obs={starts:0,comparisons:0,checked:0,ratios:[]};
for(const [M,K] of [[12,4],[16,5],[20,6]]){
  const U=2**M,D=2**K,counts=new Map(),burn=[];
  for(let x=U;x<2*U;x++){
    let y=x,b=0;
    for(let j=0;j<K;j++){b+=y%2;y=T(y)}
    counts.set(y,1+(counts.get(y)||0));obs.starts++;
    const R=D*y-3**b*x;
    assert(R>=0);
    if(R<=4*D)burn.push([y,b]);
  }
  for(const m of [5,21,53,151,513,1023]){
    const E=new Set();
    for(let x=U+(1-U%m+m)%m;x<2*U;x+=m){
      let y=x;for(let j=0;j<K;j++)y=T(y);E.add(y);
    }
    assert(E.size<=2*U/m);
    const hist=new Map();let outside=U;
    for(const y of E)outside-=counts.get(y);
    for(const [y,b] of burn)if(E.has(y)){
      const key=y*(K+1)+b;hist.set(key,1+(hist.get(key)||0));
    }
    for(const [key,value] of hist){
      assert((value-1)*3**(key%(K+1))<=4*D);
      obs.checked++;
    }
    obs.comparisons++;if(m===1023)obs.ratios.push(outside/U);
  }
}
console.log(obs);
