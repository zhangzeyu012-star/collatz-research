'use strict';
const assert=require('node:assert/strict');
const {log2,sqrt,log}=Math;
const lambda=log2(3);
const entropy=x=>-x*log2(x)-(1-x)*log2(1-x);
const vv=.266*lambda+.00002;
const slack=[1-entropy(.975/lambda)-.038,1-entropy((1-.025/.95)/lambda)-.037,
  1-entropy(1/lambda)-.05,1-entropy(.95/lambda)-.028,
  vv*(1-entropy(.266/vv))-.021,
  .266*2.7*(1-entropy(1/2.7))-.034,
  .744-.44-.270*1.001*(2.7-lambda),.429-.27*1.001*lambda];
assert(slack.every(x=>x>0));
console.log('numeric minimum slack',Math.min(...slack));

// Independent ballot check of the finite change of measure in equation (9).
// Divide all three numerators by 2^(2n).
let total=0;
for(let n=1;n<=17;n++){
  let left=0n,right=0n,mid=0n;
  for(let w=0;w<2**n;w++){
    let a=0,rev=0,p=2**n,r=2**n,peak=0,pre=p,low=Infinity;
    for(let j=0;j<n;j++){
      a+=(w>>j)&1; rev+=(w>>(n-j-1))&1;
      p=3**a*2**(n-1-j);r=3**rev*2**(n-1-j);
      peak=Math.max(peak,p);low=Math.min(low,r);
      if(j<n-1)pre=Math.max(pre,p);
    }
    left+=BigInt(Math.max(2**n-peak,0));
    mid+=BigInt(Math.max(0,p-pre));
    if(low>2**n)right+=BigInt(r)-BigInt(r)*2n**BigInt(n)/BigInt(low);
    total++;
  }
  assert.equal(left,mid);assert.equal(left,right);
}
console.log({total});

// Truncate only the number of odd inverse steps. z is a positive integer representative,
// and v=p/q is the current multiplier times the initial height ratio.
let roots=0,marked=0,visits=0;
function simple(z,p,q,d){
  if(p<q)return [0,0,1];
  const e=simple(2*z,p,2*q,d);
  const o=d&&z%3===2?simple((2*z-1)/3,p*3,2*q,d-1):[0,0,1];
  let h=p,k=q;
  for(const [_,u,v] of [e,o])if(u*k>h*v){h=u;k=v;}
  return [1+e[0]+o[0],h,k];
}
function blocked(z,p,q,d,word,exits){
  let count=0,max=p/q;
  for(let l=1;2**(l-1)*q<=p;l++){
    count++;
    if(!d)continue;
    const num=2**l*z-1;
    if(num%3===0){
      const u=blocked(num/3,3*p,2**l*q,d-1,word+l+',',exits);
      count+=u[0];max=Math.max(max,u[1]);
    }
  }
  if(z%3){
    let j=1;while(2**(j-1)*q<=p)j++;
    const valid=[];
    for(let l=j;l<j+6;l++){
      const m=2**l*z%9;
      if(m===4||m===7)valid.push(l);
    }
    assert.equal(valid.length,2);
    const l=valid[0];
    assert(3*p*128>=3*2**l*q);
    exits.push(word+l+',');
    marked++;
  }
  return [count,max];
}
for(let d=0;d<=7;d++){
  for(let z=1;z<=3**d;z++){
    for(const [p,q] of [[1,1],[3,2],[7,3],[5,1],[16,1]]){
      const [size,u,v]=simple(z,p,q,d),cut=[];
      const [count,max]=blocked(z,p,q,d,'',cut);
      assert.equal(size,count);assert.equal(max,u/v);
      cut.sort();
      for(let i=1;i<cut.length;i++)assert(!cut[i].startsWith(cut[i-1]));
      roots++;visits+=count;
    }
  }
}
console.log({roots,marked,visits});

// Compare a graph decomposition with direct paths. The direct test terminates on
// an exit or a repeated state, and therefore does not assume the conjecture.
const T=x=>x%2?(3*x+1)/2:x/2;
function components(N){
  const parent=Array.from({length:N+1},(_,i)=>i);
  function root(x){while(parent[x]!==x){parent[x]=parent[parent[x]];x=parent[x];}return x;}
  for(let x=1;x<=N;x++){
    const y=T(x);
    if(y<=N)parent[root(x)]=root(y);
  }
  const c=new Map();
  for(let x=1;x<=N;x++){
    const r=root(x);
    if(!c.has(r))c.set(r,{min:x,n:0,last:0});
    const obj=c.get(r);obj.n++;
    if(T(x)>N){assert(!obj.last);obj.last=T(x);}
  }
  return x=>c.get(root(x));
}
let graphs=0,checked=0,extra=0,clip=0;
for(const N of [13,51,255,1024,8192,65536]){
  const component=components(N),pathMinimum=new Int32Array(N+1);
  const labels=new Map();
  for(let x=1;x<=N;x++){
    let z=x,m=x;
    const seen=new Set();
    while(z<=N&&!seen.has(z)){
      seen.add(z);m=Math.min(m,z);z=T(z);
    }
    const y=component(x);
    assert.equal(y.last,z>N?z:0);
    assert(m>=y.min);
    pathMinimum[x]=m;
    const key=y.last||-Math.min(...seen); // for cycles the minimum can depend on entry
    if(y.last){
      if(!labels.has(key))labels.set(key,{n:0,min:x});
      labels.get(key).n++;
    }
    checked++;
  }
  for(const [key,o] of labels){
    assert.equal(component(o.min).last,key);assert.equal(component(o.min).n,o.n);
  }
  for(const t of [1.5,2,3,5,8,13]){
    let linked=0,hit=0;
    const counts=new Map();
    for(let x=1;x<=N;x++){
      const y=component(x);
      if(N>t*y.min)linked++;
      if(N>t*pathMinimum[x])hit++;
      if(!counts.has(y))counts.set(y,0);counts.set(y,counts.get(y)+1);
    }
    const upper=[...counts.keys()].filter(y=>N<=t*y.min);
    assert.equal(linked+upper.reduce((s,y)=>s+y.n,0),N);
    for(const cap of [1,3,16,64]){
      let n=0;
      for(let k=0;k<cap;k++)n+=upper.filter(y=>y.n>k).length;
      assert.equal(n,upper.reduce((s,y)=>s+Math.min(cap,y.n),0));clip++;
    }
    assert(linked>=hit);extra+=linked-hit;graphs++;
    if(N===65536&&t===8)console.log({N,t,linked,hit,extraAtThisScale:linked-hit});
  }
}
console.log({graphs,checked,extra,clip});

// Check distinct-depth harmonic charging by building genuine first-entry preimages.
let charged=0,triple=0;
for(const B of [7,18,45,99,200]){
  const origins=new Set();
  function extend(y,z,depth,cost){
    if(depth>0){
      assert(!origins.has(z));origins.add(z);
      let v=z,d=0,j=0;
      while(v>B){d+=v%2;j++;v=T(v);}
      assert.deepEqual([v,d,j],[y,depth,cost]);charged++;
    }
    for(let a=1;cost+a<=17;a++){
      const num=2**a*z-1;
      if(!(num%3)&&num/3>B)extend(y,num/3,depth+1,cost+a);
    }
  }
  for(let y=Math.floor(B/2)+1;y<=B;y++)extend(y,y,0,0);
  for(let x=1;x<=64*B;x++){
    let v=x;
    for(let i=0;v>B&&i<500;i++)v=T(v);
    if(v%3===0&&v<=B){const q=x/v;assert(Number.isInteger(log2(q)));triple++;}
  }
}
console.log({charged,triple});
