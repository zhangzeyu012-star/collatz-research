'use strict';
// Integer supersolution for four independent 3-adic Syracuse offsets.
// Node.js, no dependencies. The floats in the report are for display only.
const assert=require('node:assert/strict');
const q=81,r=27,d=54,m=d**3,n=m*q;
const S=157,P=93,D=S+P,scale=10**10,iterations=60;
const auditOnly=process.argv.includes('--audit-only');
const pow=[1];
for(let j=1;j<d;j++)pow.push(2*pow[j-1]%q);
assert.equal(2*pow[d-1]%q,1);
assert.equal(new Set(pow).size,d);
const F=new Float64Array(n/3).fill(scale),G=new Float64Array(n);
const pos=new Int32Array(d),vals=new Float64Array(d);
const start=Date.now();
// For each cyclic line, round upwards from an upper bound on its fixed point.
// Numerators are below 250*3*10^12+250. Math.floor((num+249)/250)
// is exact here: quotient < 2^42, separation 1/250 > 2^-10.
function conv(){
  let t=0;
  for(let j=0;j<d;j++){
    vals[j]=G[pos[j]];
    t=Math.max(t,vals[j]);
  }
  for(let j=0;j<d;j++)t=Math.floor((P*t+S*vals[j]+D-1)/D);
  for(let j=0;j<d;j++){
    G[pos[j]]=t;
    t=Math.floor((P*t+S*vals[j]+D-1)/D);
  }
}
assert(Number.isSafeInteger(3*10**12*D+D)&&3*10**12<2**42);
// Independent test of directions, division by 3, normalization and ceilings.
// Here the four geometric residues are enumerated WITHOUT normalizing the
// first coefficient until after the subtraction and division.
function audit(){
  const den=(250n**54n-93n**54n)**4n;
  let tested=0;
  for(const [A,B,C,target] of [[0,27,27,0],[3,32,51,67],[19,45,21,34],[22,39,5,75],[4,2,37,7]]){
    const sums=new Float64Array(213);
    for(let i=1;i<=54;i++)for(let j=1;j<=54;j++)for(let k=1;k<=54;k++){
      const t=target+324-pow[54-i]-pow[(A+54-j)%54]-pow[(B+54-k)%54];
      const base=((A+i+54-j)%54*54+(B+i+54-k)%54)*54;
      for(let l=1;l<=54;l++){
        const z=t-pow[(C+54-l)%54];
        if(z%3!==0)continue;
        const id=(base+(C+i+54-l)%54)*27+z/3*pow[i%54]%27;
        sums[i+j+k+l-4]+=3*F[id];
      }
    }
    let num=0n;
    for(let j=0;j<=212;j++)num+=BigInt(sums[j])*93n**BigInt(j)*250n**BigInt(212-j);
    num*=157n**4n;
    const got=BigInt(G[((A*54+B)*54+C)*81+target]);
    assert(den*got>=num&&den*got<num+7n*den);
    tested++;
  }
  console.log({directChecks:tested,terms:tested*54**4});
}
for(let k=0;k<=(auditOnly?0:iterations);k++){
  if(k===0)for(let j=0;j<F.length;j++)F[j]=1+(j*1000003+17)%9999991;
  if(k===1)F.fill(scale);
  G.fill(0);
  for(let a=0,v=0,w=0;a<d;a++)for(let b=0;b<d;b++)for(let c=0;c<d;c++,v+=q,w+=r){
    const y=1+pow[a]+pow[b]+pow[c];
    for(let j=0;j<r;j++)G[v+(3*j+y)%q]=3*F[w+j];
  }
  // Random shifts by -xi2,-xi3,-xi4.
  for(let step=q;step<n;step*=d){
    for(let i=0;i<n;i+=step*d)for(let j=0;j<step;j++){
      for(let l=0;l<d;l++)pos[l]=i+j+l*step;
      conv();
    }
  }
  // Random shift by +xi1 on all three exponents, multiplying target by 2^xi1.
  for(let b=0;b<d;b++)for(let c=0;c<d;c++)for(let y=0;y<q;y++){
    let z=y;
    for(let j=0;j<d;j++){
      pos[(d-j)%d]=((j*d+(b+j)%d)*d+(c+j)%d)*q+z;
      z=2*z%q;
    }
    conv();
  }
  if(k===0){audit();continue;}
  let hi=0,ma=0,mi=Infinity,slack=Infinity;
  for(let j=0,v=0,w=0;j<m;j++,v+=q)for(let z=0;z<r;z++,w++){
    const u=Math.max(G[v+z],G[v+z+r],G[v+z+2*r]);
    hi=Math.max(hi,u/F[w]);
    slack=Math.min(slack,1263*F[w]-1250*u);
    F[w]=u;ma=Math.max(ma,u);mi=Math.min(mi,u);
  }
  assert(mi>0&&ma<=10**12);
  if(k%10===0||k===iterations)console.log({k,mi,ma,slack,log2Ratio:Math.log2(hi),sec:(Date.now()-start)/1000});
  if(k===iterations)assert(slack>0);
}
