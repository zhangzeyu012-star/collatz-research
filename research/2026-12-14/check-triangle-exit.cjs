// node check-triangle-exit.cjs
// Finite checks of the arithmetic and counting ingredients. Not an asymptotic test.
'use strict';
const assert=require('node:assert/strict');
const mod=(x,m)=>(x%m+m)%m;
function pow2inverse(k,m){
  let a=1;
  while(k-->0)a=a%2===0?a/2:(a+m)/2;
  return a;
}
const gamma=Math.log2(9), beta=1/gamma;
let black=0,classes=0,links=0,points=0,exits=0;
// Use a larger cutoff to create many small triangles. Verify separation only
// at radius 1 here. Arithmetic of class membership uses exact integers.
for(const [p,R] of [[9,1],[7,5],[3,11],[0,101],[6,35]]){
  const M=3**p*R;
  for(let f=1;f<=33;f+=2){
    if(f%3===0||[5,7,11].some(q=>R%q===0&&f%q===0))continue;
    const H=R===1?Math.floor(p/2):12, Ymax=120;
    const eps=1/41,grid=new Map(), groups=new Map();
    let fj=f%M;
    for(let j=1;j<=H;j++,fj=fj*9%M){
      for(let l=1;l<=Ymax;l++){
        points++;
        let u=(fj*pow2inverse(l-1,M))%M;
        if(2*u>M)u-=M;
        assert.ok(u!==0);
        if(Math.abs(u)>eps*M)continue;
        black++;
        const z={j,l,u};
        const id=(BigInt(u)*2n**BigInt(l)*9n**BigInt(H-j)).toString();
        for(let a=j-1;a<=j;a++)for(let b=l-1;b<=l+1;b++){
          let h=grid.get(a+','+b);
          if(h){assert.equal(id,h);links++;}
        }
        if(!groups.has(id))groups.set(id,[]);
        groups.get(id).push(z);
        grid.set(j+','+l,id);
      }
    }
    for(let [id,g] of groups){
      classes++;
      let x0=Math.min(...g.map(z=>z.j)),Y=Math.max(...g.map(z=>z.l));
      let tip=g.find(z=>z.j===x0&&z.l===Y);
      assert.ok(tip);
      let v=Y-Math.log2(eps*M/Math.abs(tip.u));
      for(let x=x0;x<=H;x++)for(let y=1;y<=Y;y++){
        assert.equal(grid.get(x+','+y)===id, y>=v+gamma*(x-x0)-1e-12);
      }
      for(let z of g){
        let steps=Math.floor((Y-z.l)/10);
        assert.ok(z.l+10*steps>=v+gamma*(z.j+2*steps-x0)-1e-12);
        exits++;
      }
    }
  }
}
// Exact pair-swap identity and trit lifting compatibility for all words of
// up to 6 letters, total cost at most 16, all feasible moduli in this list.
let shifts=0,swaps=0,words=0;
const Z=(w,m)=>{
  let s=0,z=0,q=1;
  for(const a of w){s+=a;z=(z+q*pow2inverse(s,m))%m;q=3*q%m;}
  return z;
};
function rec(w,s){
  if(w.length){
    words++;
    for(let m of [1,3,5,7,9,35]){
      let d=3**w.length,M=d*m,z=Z(w,M);
      for(let b=0;b<m;b++){
        const u=(z+d*(b*pow2inverse(s,M)%M))%M;
        assert.equal(u%d,Z(w,d));
        shifts++;
      }
      for(let i=0,v=0;i+1<w.length;i+=2){
        v+=w[i]+w[i+1]; if(w[i]+w[i+1]!==3) continue;
        const a=w.slice();[a[i],a[i+1]]=[a[i+1],a[i]];
        const sign=w[i]===1?1:-1;
        assert.equal(mod(sign*(z-Z(a,M)),M),3**i*pow2inverse(v-1,M)%M);
        swaps++;
      }
    }
  }
  if(w.length<6)for(let a=1;s+a<=16;a++)rec(w.concat(a),s+a);
}
rec([],0);
// Toy member of the nested interval count, with L=16 and B=256.
// Every tested parent cell contains one central tip close to some exits.
// Compute all possible skip signatures, compare to iterated child count.
const L=16,B=L*L,m=3,size=L*B**(m-1);
let hist=Array(1<<m).fill(0), maxChildren=0;
for(let x=0;x<size;x++){
  let sig=0;
  for(let j=0,r=1;j<m;j++,r*=B){
    let offset=x%(r*L),tip=Math.floor(L*r/2);
    if(Math.abs(offset-tip)<=2*r)sig|=1<<j;
  }
  hist[sig]++;
}
for(let r=1;r<=B**(m-1);r*=B){
  for(let t=-2*r;t<=L*r+2*r;t++){
    let hits=0;
    for(let k=0;k<L;k++)if(k*r<=t+2*r&&(k+1)*r-1>=t-2*r)hits++;
    maxChildren=Math.max(hits,maxChildren);
  }
}
assert.ok(maxChildren<=7);
for(let i=0;i<hist.length;i++){
  let a=i.toString(2).split('1').length-1;
  let count=hist.reduce((s,v,j)=>s+((i&j)===i?v:0),0);
  assert.ok(count<=size*(maxChildren/L)**a);
}
console.log({points,black,classes,links,exits,words,shifts,swaps,size,maxChildren,hist});

