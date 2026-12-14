// Certified rank lower bounds over Q(i) by reduction modulo 1009, i -> 469.
'use strict';
const assert=require('node:assert/strict');
const p=1009,mod=x=>((x%p)+p)%p;
function pow(x,n){let v=1;for(let i=0;i<n;i++)v=mod(v*x);return v;}
function mon(n,d){
  if(n===1)return [[d]];
  const ans=[];
  for(let k=0;k<=d;k++)for(const m of mon(n-1,d-k))ans.push([k,...m]);
  return ans;
}
const vec=(n)=>new Uint16Array(n);
function reduce(M){
  const rows=M.length,cols=M[0].length,piv=[];
  for(let j=0;j<cols&&piv.length<rows;j++){
    let a=piv.length,b=a;
    while(b<rows&&!M[b][j])b++;
    if(b===rows)continue;
    [M[a],M[b]]=[M[b],M[a]];
    const inv=pow(M[a][j],p-2);
    for(let k=j;k<cols;k++)M[a][k]=M[a][k]*inv%p;
    for(let i=0;i<rows;i++)if(i!==a&&M[i][j]){
      const v=p-M[i][j];
      for(let k=j;k<cols;k++)M[i][k]=(M[i][k]+v*M[a][k])%p;
    }
    piv.push(j);
  }
  const basis=[];
  for(let j=0;j<cols;j++)if(!piv.includes(j)){
    const v=vec(cols);v[j]=1;
    piv.forEach((k,i)=>v[k]=mod(-M[i][j]));basis.push(v);
  }
  return {rank:piv.length,basis};
}
const orbit=[];
function setOrbit(weights,wrap=1){
  orbit.length=0;
  for(let k=0;k<4;k++)for(let l=0;l<4;l++)
    orbit.push(weights.map((_,j)=>weights[(j+k)%4]*pow(469,l*j)*(k+j>=4?wrap:1)%p));
}
function vanishing(deg,order){
  const words=mon(4,deg),M=[];
  for(const [index,point] of orbit.entries())for(const [_,a,b,c] of mon(4,(typeof order==='number'?order:order[Math.floor(index/4)])-1)){
    const diff=[0,a,b,c];
    M.push(Uint16Array.from(words,w=>w.reduce((v,e,j)=>{
      if(e<diff[j])return 0;
      for(let h=0;h<diff[j];h++)v=v*(e-h)%p;
      return v*pow(point[j],e-diff[j])%p;
    },1)));
  }
  const result=reduce(M);
  console.log({deg,order,rows:M.length,cols:words.length,rank:result.rank});
  return {words,...result};
}
function products(forms,n,raise){
  const deg=forms.words[0].reduce((a,b)=>a+b),out=mon(n,deg+raise);
  const ids=new Map(out.map((w,i)=>[w.join(),i])),M=[];
  for(const f of forms.basis)for(const b of mon(n,raise)){
    const row=vec(out.length);
    forms.words.forEach((w,i)=>{
      if(f[i]&&w.slice(n).every(x=>x===0)){
        const key=b.map((x,j)=>x+w[j]).join();
        row[ids.get(key)]=f[i];
      }
    });
    M.push(row);
  }
  const result=reduce(M);
  console.log({n,raise,rows:M.length,cols:out.length,rank:result.rank});
  return result;
}
assert.equal(pow(469,2),p-1);
for(let d=2;d*d<=p;d++)assert(p%d);
function check(){
  const cubics=vanishing(3,1);
  assert.equal(cubics.rank,16);
  assert.equal(products(cubics,4,1).rank,16);
  const octics=vanishing(8,3);
  assert.equal(octics.rank,160);
  assert.equal(products(octics,3,14).rank,276);
  for(const orders of [[2,2,1,1],[2,1,2,1],[2,2,2,0]]){
    const forms=vanishing(4,orders);
    if(forms.rank<35)assert.equal(products(forms,4,1).rank,4*forms.basis.length);
  }
}
setOrbit([27,18,12,8]);
check();
for(const exponent of [1,-1,2,-2,3,-3,4,-4]){
  const wrap=pow(2*pow(3,p-2)%p,exponent<0?p-1+exponent:exponent);
  console.log({exponent,wrap});setOrbit([1,1,1,1],wrap);check();
}
