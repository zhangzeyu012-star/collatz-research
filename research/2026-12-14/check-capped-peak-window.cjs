'use strict';
const assert=require('node:assert/strict');
// Independent integer check on trees cut at both cost and odd depth.
const depth=8,L=19;
function T(x){return x%2?(3*x+1)/2:x/2}
let tests=0,trees=0,events=0,returns=0,deltas=0,far=0,both=0;
for(const y of [1,5,7,11,17,23,29,41,53,85,91,199,991,1093,2185,6559,59047]){
  const layer=Array.from({length:depth+1},()=>[]);
  function walk(x,b,s,ms){
    const M=3**b/2**s, weight=M*2**L;
    assert(Number.isSafeInteger(weight));
    const path=ms.concat(M);
    assert.equal(3*y,3*x*M+path.slice(1).reduce((a,v)=>a+v,0));
    layer[b].push({path,weight,x});
    if(b===depth)return;
    for(let a=1;s+a<=L;a++){
      const xx=(2**a*x-1)/3;
      if(!Number.isInteger(xx))continue;
      let z=xx;assert(z%2===1);
      for(let k=0;k<a;k++){assert.equal(z%2,k?0:1);z=T(z);}
      assert.equal(z,x);walk(xx,b+1,s+a,path);
    }
  }
  walk(y,0,0,[]);trees++;
  for(const nodes of layer){
    assert.equal(nodes.length,new Set(nodes.map(v=>v.x)).size);
    tests+=nodes.length;
  }
  for(const W of [.2,.5,.8,1,1.25,2])for(const u of [.6,.9,1,1.75,3]){
    if(u<=W)continue;
    for(const q0 of [-1,0,1,2]){
      const q=j=>q0<0?0:Math.min(depth-j,q0+Math.floor(Math.max(0,j-3)/2));
      const seen=(path,j)=>path.slice(0,j+1).some(x=>x>W);
      const accepted=(p,j)=>seen(p,j)&&p.slice(j).every(x=>x<=u);
      function mass(n,f){
        let s=0;for(const w of layer[n])if(f(w.path))s+=w.weight;
        assert(Number.isSafeInteger(s));return s;
      }
      let A=mass(q(0),p=>accepted(p,0));
      for(let j=0;j<depth;j++){
        const n=j+1+q(j+1);
        const next=mass(n,p=>accepted(p,j+1));
        const fresh=mass(n,p=>accepted(p,j+1)&&!seen(p,j));
        const back=mass(n,p=>accepted(p,j+1)&&p[j]>u);
        const cont=mass(n,p=>accepted(p,j));
        assert.equal(next,fresh+back+cont);
        if(back)returns++;if(fresh&&back)both++;
        if(A!==cont)deltas++;
        assert(n>=j+q(j)&&n<=j+q(j)+2);
        if(n===j+q(j))assert.equal(cont,A);
        A+=fresh+back+(cont-A);
        assert.equal(next,A);events++;
      }
      const high=mass(depth,p=>p[depth]>u);
      const never=mass(depth,p=>!seen(p,depth));
      assert.equal(A+high+never,mass(depth,()=>true));
    }
  }
}
console.log({trees,tests,events,returns,both,deltas});
assert(returns&&both&&deltas);
// Running minima in arbitrary translated intervals, multiplier tests only.
let survived=0,checked=0;
for(const l of [3,4,5,6])for(const r of [0,1,2,3]){
  const K=2*l*(2+r);
  for(const start of [1n,1234567n,2n**100n+29n]){
    for(let z=start;z<start+2n**BigInt(l+r);z++){
      const xs=[z],p=[1n<<BigInt(K)];
      for(let j=0;j<K;j++){
        const odd=xs[j]%2n;
        xs.push(odd?(3n*xs[j]+1n)/2n:xs[j]/2n);
        p.push((odd?3n:1n)*p[j]/2n);
      }
      checked++;if(p.some(v=>v*(1n<<BigInt(r))<p[0]))continue;
      let k=0;
      while(true){
        assert(k<=K-2*l);
        const offset=p[0]*xs[k]-p[k]*z;
        assert(offset>=0n && 2n*offset<=BigInt(k)*p[0]);
        const d=p.slice(k+1,k+2*l+1).findIndex(v=>2n*v<p[k]);
        if(d<0)break;
        k+=d+1;
      }
      survived++;if(k)far++;
    }
  }
}
console.log({checked,survived,far});
// A separate numerical scan, with infinite geometric cost at each step.
// Whole D and H tables are obtained by traversing the complete doubling cycle.
let D=Float64Array.of(1),H=Float64Array.of(1);
const levels=[D];
for(let b=1;b<=14;b++){
  const d=D.length,n=3*d,DN=new Float64Array(n),HN=new Float64Array(n);
  const half=y=>y%2?(y+n)/2:y/2;
  let y=1,v=0,h=1;
  for(let lap=0;lap<2;lap++){
    for(let i=0;i<2*d;i++){
      y=half(y);v/=2;h=Math.max(h/2,1);
      if(y%3===2){
        const z=((2*y-1)/3)%d;v+=1.5*D[z];h=Math.max(h,1.5*H[z]);
      }
      DN[y]=v;HN[y]=h;
    }
    if(!lap)v/=1-2**(-2*d);
  }
  HN[0]=1;D=DN;H=HN;levels.push(D);
  assert(Math.abs(D.reduce((a,r)=>a+r,0)/n-1)<1e-9);
  // From a state with i odd letters and m total cost already spent.
  // If m+(b-i) >= ceil(b*log2(3)), the suffix cap is automatic.
  const mins=Array.from({length:b+1},(_,i)=>Math.ceil(Math.log2(3)*i));
  let lower=[levels[0]];
  for(let i=b-1;i>=0;i--){
    const k=b-i,Q=3**k,top=mins[b]-k;
    const row=[];row[top]=levels[k];let next=row[top];
    for(let m=top-1;m>=mins[i];m--){
      const cur=new Float64Array(Q),child=lower[m+1];
      for(let z=0;z<Q;z++){
        cur[z]=.5*next[2*z%Q];
        if(z%3===2&&m+1>=mins[i+1])
          cur[z]+=1.5*child[((2*z-1)/3)%(Q/3)];
      }
      row[m]=cur;next=cur;
    }
    lower=row;
  }
  const C=lower[0];let mc=0,mr=0,ml=0,ic=0,ir=0;
  for(let z=0;z<n;z++){
    assert(C[z]<=D[z]+1e-8);
    if(H[z]===1){
      assert(Math.abs(D[z]-C[z])<1e-8);ml=Math.max(ml,D[z]);
    }
    if(C[z]>mc){mc=C[z];ic=z;}
    if(D[z]/H[z]>mr){mr=D[z]/H[z];ir=z;}
  }
  if([1,2,4,6,8,10,12,14].includes(b))
    console.log(b,ic,mc.toFixed(8),ir,mr.toFixed(8),ml.toFixed(8));
}
