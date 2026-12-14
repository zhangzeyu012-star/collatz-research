'use strict';
const h=+process.argv[2]||3, s=+process.argv[3]||.628,its=+process.argv[4]||40;
const q=3**h,r=q/3,d=2*r,m=d**3,n=m*q,p=1-s;
const pow=[1];
for(let i=1;i<d;i++)pow.push(2*pow[i-1]%q);
const start=Date.now();
console.log({h,q,d,n,s});
const F=new Float64Array(n/3).fill(1);
const G=new Float64Array(n);
const pos=new Int32Array(d),vals=new Float64Array(d);
const fac=1/(1-p**d);
function conv(){
  let t=0;
  for(let j=0;j<d;j++){
    vals[j]=G[pos[j]];
    t=p*t+s*vals[j];
  }
  t*=fac;
  for(let j=0;j<d;j++){
    G[pos[j]]=t;
    t=p*t+s*vals[j];
  }
}
for(let k=1;k<=its;k++){
  G.fill(0);
  for(let a=0,v=0,w=0;a<d;a++)for(let b=0;b<d;b++)for(let c=0;c<d;c++,v+=q,w+=r){
    const y=1+pow[a]+pow[b]+pow[c];
    for(let j=0;j<r;j++)G[v+(3*j+y)%q]=3*F[w+j];
  }
  for(let step=q;step<n;step*=d){
    for(let i=0;i<n;i+=step*d)for(let j=0;j<step;j++){
      for(let l=0;l<d;l++)pos[l]=i+j+l*step;
      conv();
    }
  }
  // For the first coefficient we need positive shifts, so index lines in reverse.
  for(let b=0;b<d;b++)for(let c=0;c<d;c++)for(let y=0;y<q;y++){
    let z=y;
    for(let j=0;j<d;j++){
      pos[(d-j)%d]=((j*d+(b+j)%d)*d+(c+j)%d)*q+z;
      z=2*z%q;
    }
    conv();
  }
  let hi=0,lo=Infinity,ma=0,mi=Infinity;
  for(let j=0,v=0,w=0;j<m;j++,v+=q)for(let z=0;z<r;z++,w++){
    const u=Math.max(G[v+z],G[v+z+r],G[v+z+2*r]);
    hi=Math.max(hi,u/F[w]);lo=Math.min(lo,u/F[w]);
    F[w]=u;ma=Math.max(ma,u);mi=Math.min(mi,u);
  }
  if(k<=5||k%5===0||k===its)console.log(k,Math.log2(lo),Math.log2(hi),mi,ma,(Date.now()-start)/1000);
}
