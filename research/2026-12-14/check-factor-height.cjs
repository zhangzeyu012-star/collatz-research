'use strict';
// No dependencies. Exact affine sums, including arbitrary binary words whose
// input is chosen as the least positive realization. This does NOT test the
// asymptotic conclusion of the Subspace Theorem.
const assert=require('node:assert/strict');
const pow=(b,n)=>BigInt(b)**BigInt(n);
const data=W=>{
  let c=0n,a=1n,b=1n;
  for(const t of W){if(t==='1'){c=3n*c+a;b*=3n}a*=2n}
  return {a,b,c}; // T_W(x)=(b*x+c)/a
};
function sample(W){
  let x=1n;
  // Lift the candidate by a single binary digit, representing residue 0 by 2^k.
  let state=1n,th=1n,tw=1n;
  for(const bit of W){
    if(state%2n!==BigInt(bit)){x+=tw;state+=th}
    if(bit==='1'){state=3n*state+1n;th*=3n}
    state/=2n;tw*=2n;
  }
  return x;
}
let words=0,targets=0,marks=0,loops=0,negative=0,discarded=0;
function run(W,m,ts){
  const x=sample(W),states=[x],two=[1n],three=[1n];
  for(const bit of W){
    let t=states.at(-1);
    assert.equal(t%2n,BigInt(bit));if(bit==='1')t=3n*t+1n;
    states.push(t/2n);two.push(two.at(-1)*2n);three.push(three.at(-1)*(bit==='1'?3n:1n));
  }
  const V=new Set(),edges=new Set();
  for(let i=0;i<=W.length-m;i++){
    V.add(W.slice(i,i+m));if(i<W.length-m)edges.add(W.slice(i,i+m+1));
  }
  const periodic=e=>{
    for(let i=1;2*i<=m;i++)if(e.slice(i)===e.slice(0,-i))return true;
    return false;
  };
  let branching=0;
  const tagged=new Set(),next=new Map(),entry=new Set([W.slice(0,m)]);
  for(const v of V){
    const out=[v+'0',v+'1'].filter(w=>edges.has(w));
    if(out.length===2)branching++;
    for(const e of out){
      if(out.length===2&&!periodic(e)){tagged.add(e);entry.add(e.slice(1))}
      else{assert(!next.has(v));next.set(v,e.slice(1))}
    }
  }
  assert(branching<=edges.size-V.size+1&&tagged.size<=2*branching);
  const last=new Map(),positions=[];
  for(let i=0;i<W.length-m;i++){
    const e=W.slice(i,i+m+1);
    if(tagged.has(e)){
      assert(!last.has(e)||2*(i-last.get(e))>m);
      last.set(e,i);positions.push(i);marks++;
    }
  }
  // Precompute every possible unmarked stretch, by its entry and exit vertices.
  const table=new Map();
  for(const v of entry){
    let u=v,path='',seen=new Map();
    while(u!==undefined&&!seen.has(u)){
      seen.set(u,path.length);path+=u[0];u=next.get(u);
    }
    const head=(u===undefined?path.length:seen.get(u)),period=path.slice(head);
    assert(path.length<=V.size);
    table.set(v,{seen,head,period,path});
  }
  for(const t of ts){
    assert(t<=W.length-m);
    let a=0n,b=1n,p=0;
    function add(c,d){
      a=a*three[p]*d+b*two[p]*c;b*=three[p]*d;
    }
    function plain(S){
      assert.equal(W.slice(p,p+S.length),S);
      const z=data(S);add(z.c,z.b);p+=S.length;
    }
    function cycles(S,count){
      if(!count)return;
      assert.equal(W.slice(p,p+count*S.length),S.repeat(count));
      const z=data(S);assert(z.a!==z.b);if(z.b<z.a)negative++;
      add(z.c,z.b-z.a);p+=count*S.length;add(-z.c,z.b-z.a);loops++;
    }
    function stretch(y,final){
      const {seen,head,period,path}=table.get(W.slice(p,p+m));
      const len=y-p;
      if(len<head){
        if(!final){assert.equal(seen.get(W.slice(y,y+m)),len);plain(path.slice(0,len))}
        return;
      }
      plain(path.slice(0,head));assert(period.length>0);
      cycles(period,Math.floor((len-head)/period.length));
      if(!final){
        const stop=seen.get(W.slice(y,y+m))-head;
        assert(stop>=0&&stop<period.length);plain(period.slice(0,stop));
      }
    }
    for(const j of positions){
      if(j>=t)break;
      stretch(j,false);assert.equal(p,j);plain(W[j]);
    }
    stretch(t,true);
    assert(p<=t&&t-p<=V.size);
    if(p<t)discarded++;
    assert.equal((b*x+a)*three[p],b*two[p]*states[p]);
    targets++;
  }
  words++;
}
for(let mask=0;mask<4096;mask++){
  const W=mask.toString(2).padStart(12,'0');
  for(let m=1;m<=6;m++)run(W,m,[0,3,12-m]);
}
for(const block of ['0','1','10','001','1110','110101']){
  const W=block.repeat(80)+'1010011'+block.repeat(70)+'11100101000';
  for(let m=6;m<20;m++)run(W,m,[10,70,80*block.length+8,W.length-m]);
}
console.log({words,targets,marks,loops,negative,discarded});
// Check that shifted rows have distinct leading columns and triangular minors.
for(let h=1;h<=8;h++){
  const supp=[[0,1,1],[0,0,0],[2,0,0],[1,-1,1],[1,0,1]];
  const cmp=(a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2];
  supp.sort(cmp);
  const piv=[];
  for(let i=-h;i<=h;i++)for(let j=-h;j<=h;j++){
    const row=supp.map(([a,b,k])=>[a+i,b+j,k]);
    assert(row.slice(1).every(t=>cmp(row[0],t)<0));piv.push(row[0].join(','));
  }
  assert.equal(new Set(piv).size,(2*h+1)**2);
}
