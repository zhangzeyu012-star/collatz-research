'use strict';
const assert=require('node:assert/strict');
const H=x=>x>0?-x*Math.log2(x):0;
const entropy=p=>H(p)+H(1-p);
function verify(p,depth){
  let old=Float64Array.of(1),prevBit=entropy(p),sumBits=0;
  for(let b=1;b<=depth;b++){
    const q=old.length*3,r=1-p;
    const law=new Float64Array(q),odd=new Float64Array(q);
    const visited=new Uint8Array(q);
    for(let i=2;i<q;i+=3)odd[i]=p*old[((2*i-1)/3)%old.length];
    // Around each orbit under doubling: law[x]=odd[x]+r*law[2x].
    for(let i=0;i<q;i++)if(!visited[i]){
      let j=i,c=1,z=0;
      do{visited[j]=1;z+=c*odd[j];c*=r;j=2*j%q;}while(j!==i);
      law[i]=z/(1-c);
      while(true){
        let t=j%2?(j+q)/2:j/2;
        if(t===i)break;
        law[t]=odd[t]+r*law[j];j=t;
      }
    }
    let mass=0,peak=0,bit=0,error=0,h=0;
    for(let i=0;i<q;i++){
      const even=r*law[2*i%q],a=odd[i],z=law[i];
      assert(Math.abs(even+a-z)<1e-13);
      mass+=z;peak=Math.max(peak,z);
      bit+=H(a)+H(even)-H(z);h+=H(z);error+=Math.min(a,even);
      if(i%3===0)assert.equal(z,0);
    }
    for(let i=0;i<old.length;i++)assert(Math.abs(law[i]+law[i+old.length]+law[i+2*old.length]-old[i])<1e-12);
    if(b===1)assert(Math.abs(law[2]-1/(2-p))<1e-13);
    assert(Math.abs(mass-1)<1e-9);
    assert(bit<=prevBit+1e-10 && 2*error<=bit+1e-10);
    assert(peak>=p**b-1e-10 && peak<=p**b/(2*p-1)+1e-10);
    prevBit=bit;sumBits+=bit;
    // H(Y_b)-H(Y_{b-1}) = (H(p)-h_b)/p.
    assert(Math.abs(h-(b*entropy(p)-sumBits)/p)<1e-8);
    if([1,2,3,4,6,8,10,12,14].includes(b)){
      console.log([b,q,bit,error,h,peak].map(x=>x.toFixed(9)).join(' '),law.indexOf(peak),law[q-1]);
    }
    old=law;
  }
}
// e=3, small exceptional lengths: enumerate all words by exact input class.
for(let b=1;b<=9;b++){
  const n=b+3,counts=new Map();
  for(let x=1;x<2**n;x+=2){
    let y=x,e=0;
    for(let j=0;j<n;j++){
      if(y%2)y=(3*y+1)/2;
      else {y/=2;e++;}
    }
    if(e===3)counts.set(y%3**b,(counts.get(y%3**b)||0)+1);
  }
  assert.equal(Math.max(...counts.values()),1);
}
assert(37n*100n*100n**3n<26n*137n*(99n*100n**2n+37n**3n));
assert(3n**63n<2n**100n);
verify(1/Math.log2(3),14);
