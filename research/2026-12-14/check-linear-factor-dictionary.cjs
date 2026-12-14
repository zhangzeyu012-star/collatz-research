'use strict';
// Independent compressed-graph check. Uses literal strings, not affine updates.
const assert=require('node:assert/strict');
const tally={graphs:0,targets:0,loopUses:0,tagged:0,gone:0,products:0};
function test(W,n){
  const p=k=>new Set(Array.from({length:W.length-k+1},(_,j)=>W.slice(j,j+k)));
  const C=Math.ceil(p(n).size/n);
  let m=Math.floor(n/2);
  while(m<n&&p(m+1).size-p(m).size>2*C)m++;
  assert(m<n);
  const V=p(m),E=p(m+1),initial=W.slice(0,m);
  const special=new Set([initial]),mark=new Set(),next=new Map();
  function periodic(e){for(let l=1;2*l<=m;l++)if(e.slice(l)===e.slice(0,-l))return true;return false}
  for(const v of V){
    const out=[v+'0',v+'1'].filter(x=>E.has(x));
    const incoming=['0'+v,'1'+v].filter(x=>E.has(x));
    if(out.length!==1||incoming.length!==1)special.add(v);
    for(const e of out){
      if(out.length===2&&!periodic(e)){special.add(e.slice(1));mark.add(e)}
      else{assert(!next.has(v));next.set(v,e.slice(1))}
    }
  }
  assert(V.size<=(C+1)*n&&special.size<=20*(C+1));
  const dict=new Set(['0','1']),edge=new Map(),loop=new Map();
  for(const v of special){
    if(!next.has(v))continue;
    let u=v,word='';
    do{
      word+=u[0];u=next.get(u);
      assert(u!==undefined&&word.length<=V.size);
    }while(!special.has(u));
    edge.set(v,{u,word});dict.add(word);
  }
  for(const v of special){
    let u=v,word='';
    const seen=new Set();
    while(edge.has(u)&&!seen.has(u)){
      seen.add(u);word+=edge.get(u).word;u=edge.get(u).u;
      assert(word.length<=V.size);
    }
    if(u===v&&word){loop.set(v,word);dict.add(word)}
  }
  assert(dict.size<=50*(C+1));
  const flags=[];
  for(let i=0;i<=W.length-m-1;i++)if(mark.has(W.slice(i,i+m+1)))flags.push(i);
  tally.tagged+=flags.length;
  for(const t of [0,Math.floor((W.length-m)/2),W.length-m]){
    let pos=0,word='';
    function use(w,k=1){assert(dict.has(w));word+=w.repeat(k);pos+=w.length*k}
    function gap(end){
      let count=0;
      while(pos<end){
        const v=W.slice(pos,pos+m);
        assert(special.has(v));
        const cycle=loop.get(v);
        if(cycle&&cycle.length<=end-pos){
          use(cycle,Math.floor((end-pos)/cycle.length));tally.loopUses++;continue;
        }
        assert(edge.has(v));
        const w=edge.get(v).word;
        if(w.length>end-pos)break;
        use(w);count++;
      }
      assert(count<=40*(C+1));
    }
    for(const j of flags){
      if(j>=t)break;
      gap(j);assert.equal(pos,j);use(W[j]);
    }
    gap(t);assert(t-pos>=0&&t-pos<=(C+1)*n);
    if(t!==pos)tally.gone++;
    assert.equal(word,W.slice(0,pos));tally.targets++;
  }
  tally.graphs++;
}
for(let i=0;i<2**14;i++)test(i.toString(2).padStart(14,'0'),8);
for(const word of ['0','1','001','011','010011001','111010101111']){
  for(let n=8;n<=120;n+=4)test(word.repeat(140)+'1110001'+word.repeat(170)+'0001101',n);
}
// Test expansion in a quotient of a finite family of unit sequences.
// Each column records the two exponents on three samples.
const key=x=>x.slice(2).map((v,i)=>v-x[i%2]).join(',');
const add=(x,y)=>x.map((v,i)=>v+y[i]);
for(let k=0;k<30;k++){
  const units=[[0,0,0,0,0,0],[2,4,7,3,10,9],[4,3,9,2,12,8],
    [2,1,4,0,6,0],[3,6,5,5,7,5],[1,1,7,k%5,10,k%3]];
  const table=new Map(units.map(u=>[key(u),u]));
  const cmp=(x,y)=>{
    const d=x[4]-x[0]-y[4]+y[0];if(d)return d;
    for(let i=2;i<6;i++){
      const z=x[i]-x[i%2]-y[i]+y[i%2];if(z)return z;
    }
    return 0;
  };
  const support=[...table.values()].sort(cmp),piv=new Set();
  for(const v of support){
    const shifted=support.map(x=>add(x,v));piv.add(key(shifted[0]));
    for(const x of shifted.slice(1)){assert(cmp(shifted[0],x)<0);tally.products++}
  }
  assert.equal(piv.size,table.size);
}
console.log(tally);
