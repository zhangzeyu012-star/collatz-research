'use strict';
const assert=require('node:assert/strict');
// Index the units modulo 3^m by successive inverse doublings.
// At the next level the three lifts have indices j, j+n and j+2n.
function model(m){
  const q=3**m,n=2*q/3, log=new Int32Array(q).fill(-1);
  let y=1;
  for(let i=0;i<n;i++){
    assert.equal(log[y],-1);
    log[y]=i;
    y=y%2?(y+q)/2:y/2;
  }
  assert.equal(y,1);
  const idx=new Int32Array(3*n).fill(n);
  for(let i=0;i<3*n;i++){
    if(y%3===2){
      const a=log[(2*y-1)/3%q];
      if(a>=0)idx[i]=a;
    }
    y=y%2?(y+3*q)/2:y/2;
    assert.equal(log[y%q],(i+1)%n);
  }
  assert.equal(y,1);
  return {n,idx};
}
function solve({n,idx},u,v,iterations){
  const r=u/v;
  let f=new Float64Array(n+1).fill(1),g=new Float64Array(n+1);
  f[n]=0;
  for(let iter=0;iter<iterations;iter++){
    let h=0;
    for(let i=Math.max(0,3*n-200);i<3*n;i++)h=r*h+f[idx[i]];
    let k=0;
    for(let i=0;i<n;i++)g[i]=h=r*h+f[idx[k++]];
    for(let l=1;l<3;l++)for(let i=0;i<n;i++){
      h=r*h+f[idx[k++]];
      if(h>g[i])g[i]=h;
    }
    const z=1/g[0];
    for(let i=0;i<n;i++)g[i]*=z;
    [f,g]=[g,f];
  }
  // The floating iteration above only proposes the integer test vector.
  let peak=0;
  for(let i=0;i<n;i++)peak=Math.max(peak,f[i]);
  for(let i=0;i<n;i++)f[i]=Math.max(1,Math.round(f[i]/peak*1e10));
  return f;
}
function verify({n,idx},f,u,v,den=10000){
  assert(Number.isSafeInteger(u)&&Number.isSafeInteger(v)&&0<u&&u<v&&v<=1000);
  const B=1e10;
  assert.equal(f[n],0);
  let low=B;
  for(let i=0;i<n;i++){
    assert(Number.isSafeInteger(f[i])&&f[i]>0&&f[i]<=B);
    low=Math.min(low,f[i]);
  }
  // h bounds the entire remaining infinite series. Check all ceilings
  // and all super-solution inequalities by integer comparisons.
  let h=10*B;assert(10*(v-u)>=v);
  let num=0;
  for(let i=Math.max(0,3*n-200);i<6*n;i++){
    const z=h*u;
    const k=Math.ceil(z/v);
    assert(Number.isSafeInteger(z)&&k*v>=z&&(k-1)*v<z);
    h=k+f[idx[i%(3*n)]];
    if(i>=3*n){
      const a=f[i%n];
      num=Math.max(num,Math.ceil(den*h/a));
      assert(Number.isSafeInteger(num*B)&&Number.isSafeInteger(den*h)&&num*a>=den*h);
    }
  }
  const gamma=Math.log2(1.5),a=Math.log2(v/u),b=Math.log2(num/den);
  const theta=(1-a)/(gamma+b),alpha=1-gamma*theta;
  return {u,v,num,den,low,theta,alpha,base:2**alpha,perTime:alpha*gamma/(1+gamma)};
}
if(require.main===module){
  const m=Number(process.argv[2]||14),iterations=Number(process.argv[3]||200);
  const t=model(m);
  for(const u of process.argv.slice(4).map(Number).concat(process.argv.length>4?[]:[680])){
    const f=solve(t,u,1000,iterations);
    const result=verify(t,f,u,1000);
    console.log(m,iterations,result);
    if(m===14&&iterations===200&&u===680){
      assert(result.num<=10568);
      // theta=3337/5000, base C=30517/20000. Check both lines at theta
      // and the decimal logarithmic bounds entirely with integers.
      assert(40000n**5000n*2n**3337n < 30517n**5000n*3n**3337n);
      assert(10568n**3337n*(20000n*1000n)**5000n <
             10000n**3337n*(30517n*680n)**5000n);
      assert(30517n**50000n < 20000n**50000n*2n**30481n);
      assert(3n**15773n < 2n**25000n);
      assert(30481n*9227n*40n<9n*50000n*25000n);
      console.log('All lifted inequalities and integer power comparisons passed.');
    }
  }
}
module.exports={model,solve,verify};
