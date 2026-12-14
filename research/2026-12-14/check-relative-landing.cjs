'use strict';
const assert=require('node:assert/strict');
const {log,log2,sqrt,exp,floor,abs,PI}=Math;
const a=log(2),b=log(3),kappa=a-b/2,lambda=b/a;
function H(p){return -p*log2(p)-(1-p)*log2(1-p);}
const v=.629*lambda+.00002;
const slack=[
  v*(1-H(.629/v))-.0498,
  1-H(.62/lambda)-.034,
  1-H(.391)-.033,
  .998-.629*1.000001*lambda,
  1.601*(1-H(.62901/1.601))-.053,
  .995-.62*(1+1.601-.629*lambda),
  .38-.62*.629*(lambda-1)-.14,
  .594*.049-.029,
  .96*.62-.594,
  1-H(.96/lambda)-.032,
  .62*.049-.0303
];
console.log({slack});assert(slack.every(x=>x>0));

// Independently enumerate inverse words and actual forward passages.
// n = number of odd inputs, i = number of initial even inputs.
const T=x=>x%2?(3*x+1)/2:x/2;
let paths=0, tests=0, suffixes=0, evenEnd=0, longPeak=0;
for(const B of [13,35,90,251]){
  const maxCost=18;
  const known=new Map();
  function extend(z,y,M,Z,cost,word){
    if(word.length){
      const n=word.length;
      assert.equal(y*M+Z,z);
      assert.equal(M,3**n/2**cost);
      assert(!known.has(y));known.set(y,true);
      if(!(z%2))evenEnd++;
      paths++;
      for(let i=0;i<=2;i++){
        const start=y*2**i,j=i+cost;
        let x=start,d=0,seen=0,add=0,mul=1,parity='';
        const odds=[],future=[];
        for(;x>B;){
          if(x%2){odds.push(x);future.push(0);d++;}
          if(d)future[d-1]++;
          parity+=x%2;
          add=x%2?(3*add+1)/2:add/2;
          mul*=x%2?1.5:.5;
          x=T(x);seen++;
          assert(seen<=j);
        }
        assert.equal(seen,j); assert.equal(x,z);assert.equal(d,n);
        assert.equal(add,Z);assert.equal(mul*start+add,z);
        assert.deepEqual(future,word.slice().reverse());
        assert.equal(parity,'0'.repeat(i)+future.map(l=>'1'+'0'.repeat(l-1)).join(''));
        const X=start*.73;
        const delta=log(1-Z/z);
        const u=log(z/X)+a*j-b*n;
        assert(abs(log(start/X)-u-delta)<2e-13);
        assert(abs(2**(-i)*exp(u)*M/z*X-1)<1e-12);
        for(let q=0;q<=Math.min(n,3);q++){
          const n0=Math.min(1,n-q),s=word.slice(0,n0).reduce((x,y)=>x+y,0);
          const tail=word.slice(n-q),r=tail.reduce((x,y)=>x+y,0);
          const v=log(X/z)-a*(i+s+r)+(n0+q)*b;
          const free=a*(cost-s-r)-b*(n-n0-q);
          assert(abs(free-v-u)<1e-12);
          assert.deepEqual(tail.slice().reverse(),future.slice(0,q));
          suffixes++;
        }
        for(let r=1;r<n;r++){
          if(odds[r]>X/2){
            const q=future.slice(0,r).reduce((x,y)=>x+y,0);
            const mult=3**r/2**q;
            const Zr=odds[r]-y*mult;
            assert.equal(M*(odds[r]-Zr),M*y*mult);
            if(Z/z<.1){assert(mult>.2);longPeak++;}
          }
        }
        tests++;
      }
    }
    for(let l=1;l+cost<=maxCost;l++){
      const num=y*2**l-1;
      if(num%3||num/3<=B)continue;
      const m=M*3/2**l;
      extend(z,num/3,m,Z+m/3,cost+l,word.concat(l));
    }
  }
  for(let z=floor(B/2)+1;z<=B;z++)extend(z,z,1,0,0,[]);
}
console.log({paths,evenEnd,tests,suffixes,longPeak});

// Model comparison at fixed total cost. Compute the tables of legal classes
// two ways, by splitting off the initial r entries and by direct enumeration.
let products=0,groups=0;
function increase(map,key,val){map.set(key,(map.get(key)??0)+val);}
function compositions(n,limit,fn,w=[],s=0){
  if(!n){fn(w,s);return;}
  for(let x=1;s+x+n-1<=limit;x++)compositions(n-1,limit,fn,w.concat(x),s+x);
}
function residue(w){
  const mod=3**w.length;
  let u=0;
  for(let i=w.length-1;i>=0;i--){
    u=(3*u+1)%mod;
    for(let j=0;j<w[i];j++)u=(u+(u%2)*mod)/2;
  }
  return u;
}
for(let n=3;n<=7;n++){
  const L=16;
  for(let h=1;h<=n-2;h++){
    const q=Math.min(2,n-h-1);
    const joint=new Map(),model=new Map();
    compositions(n,L,(w,s)=>{
      const t=residue(w),prefix=residue(w.slice(0,h)),tail=w.slice(n-q);
      assert.equal(t%3**h,prefix);
      increase(joint,[prefix,s,...tail].join('/'),1);products++;
    });
    const middle=new Map();
    compositions(n-h-q,L,(_,s)=>increase(middle,s,1));
    compositions(h,L,(w,s)=>{
      const r=residue(w);
      compositions(q,L-s,(tail,v)=>{
        for(const [j,c] of middle){
          if(s+j+v>L)continue;
          increase(model,[r,s+j+v,...tail].join('/'),c);
        }
      });
    });
    assert.deepEqual(joint,model);
    groups+=joint.size;
  }
}
console.log({products,groups});

// Local time law for one mixing component, using an exact negative binomial
// mass formula evaluated in log space. No empirical Collatz CLT assumed.
const lf=[0];for(let n=1;n<=100000;n++)lf[n]=lf[n-1]+log(n);
function prob(d,l){
  if(d===0)return +(l===0);
  return l<d?0:exp(lf[l-1]-lf[d-1]-lf[l-d]-l*a);
}
for(const v of [64,256,1024,4096]){
  const s=b*sqrt(v)/(2*kappa**1.5),c=v/kappa;
  let mass=0,maxError=0;
  for(let l=Math.max(1,floor(c-10*s));l<=c+10*s;l++){
    const u=(a*l-v)/b,d=floor(u),p=u-d;
    if(d<=0)continue;
    const value=2*kappa/b*((1-p)*prob(d,l)+p*prob(d+1,l));
    const phi=exp(-.5*((l-c)/s)**2)/sqrt(2*PI);
    mass+=value;
    maxError=Math.max(maxError,abs(s*value-phi));
  }
  console.log({v,mass,maxError});
}

// Check the early/late partition and the graph low-entrance split.
let starts=0,high=0,late=0,both=0,compared=0;
for(const N of [257,2048,8192,65536]){
  const B=floor(N**.594),U=floor(N/3),m=floor(log2(U)-sqrt(log2(U)));
  const ids=Array.from({length:N+1},(_,i)=>i);
  function get(x){while(ids[x]!==x){ids[x]=ids[ids[x]];x=ids[x];}return x;}
  for(let x=1;x<=N;x++)if(T(x)<=N)ids[get(x)]=get(T(x));
  const stats=new Map();
  for(let x=1;x<=N;x++){
    const id=get(x);
    if(!stats.has(id))stats.set(id,{size:0,inlow:0,noLow:0,exit:0});
    const row=stats.get(id);
    row.size++;
    let v=x,j=0,first=Infinity,before=false;
    const seen=new Set();
    while(v<=N&&!seen.has(v)){
      if(v<=B){before=true;assert.equal(get(v),id);}
      seen.add(v);v=T(v);j++;
    }
    if(v>N){
      if(row.exit)assert.equal(row.exit,v);
      row.exit=v;first=j;
    }
    if(before)row.inlow++;else row.noLow++;
    if(x>=U&&x<2*U){
      const failed=id!==get(1);
      let v2=x,ever=false;
      for(let j2=1;j2<=m;j2++){v2=T(v2);if(v2>N)ever=true;}
      assert.equal(ever,first<=m);
      if(ever){assert(failed);high++;}
      if(failed&&!ever)late++;
      if(failed&&before)both++;
      starts++;
    }
  }
  for(const row of stats.values()){assert.equal(row.inlow+row.noLow,row.size);compared++;}
}
console.log({starts,high,late,both,compared});
