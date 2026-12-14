'use strict';
const assert=require('node:assert/strict');
let pairs=0,balanced=0,activeRuns=0,checks=0;
function run(z,L){
  const pos=[z],bits=[],ones=[0],C=[0];
  for(let i=0;i<L;i++){
    const bit=z%2;
    bits.push(bit);
    ones.push(ones[i]+bit);
    C.push((bit?3:1)*C[i]+bit*2**i);
    z=bit?(3*z+1)/2:z/2;
    pos.push(z);
    assert(Number.isSafeInteger(z*2**(i+1)));
    assert.equal(z*2**(i+1),3**ones[i+1]*pos[0]+C[i+1]);
  }
  return {pos,bits,ones,C};
}
for(let L=8;L<=15;L++){
  const X=2**L, m=Math.floor(L/2), groups=new Map();
  for(let x=X;x<2*X;x++){
    const t=run(x,L);
    if(Math.min(...t.pos)<X/2)continue;
    const z=t.pos[L],u=run(z,L);
    if(Math.min(...u.pos)<X/2)continue;
    const key=t.ones[L]+':'+t.bits.slice(m).join('');
    if(!groups.has(key))groups.set(key,new Map());
    groups.get(key).set(z,{u,b:t.ones[L]});
  }
  for(const g of groups.values()){
    const all=[...g.values()].sort((a,b)=>a.u.pos[0]-b.u.pos[0]);
    for(let i=0;i<all.length;i++)for(let t=0;t<i;t++){
      const {u,b}=all[t], v=all[i].u;
      const h=v.pos[0]-u.pos[0]; pairs++;
      assert(h>0 && h%3**(b-m)===0);
      let r=L;
      while(r>0 && u.ones[r]!==v.ones[r])r--;
      const d=u.ones[r];
      if(r===L)balanced++;
      let sum=0;
      for(let j=0;j<r;j++){
        if(u.bits[j]===v.bits[j] && u.ones[j]===v.ones[j])continue;
        sum+=2**j*(u.bits[j]*3**(d-u.ones[j+1])-v.bits[j]*3**(d-v.ones[j+1]));
      }
      assert.equal(sum,u.C[r]-v.C[r]);
      assert((3**d*h-sum)%2**r===0);
      for(let j=0;j<L;){
        if(u.bits[j]!==v.bits[j]){j++;continue;}
        let e=j+1;
        while(e<L && u.bits[e]===v.bits[e])e++;
        const a=u.ones[j],c=v.ones[j],l=e-j;
        if(a!==c){
          activeRuns++;
          const w=3**Math.abs(c-a)-1;
          let s=0;while(w%2**(s+1)===0)s++;
          assert(s<=2+Math.log2(L));
          const mod=2**l,coef=3**c-3**a;
          const rhs=(coef*u.pos[j])%mod;
          let solutions=0;
          for(let z=0;z<mod;z++)if((coef*z-rhs)%mod===0){
            assert((z-u.pos[j])%2**Math.max(0,l-s)===0);
            solutions++;checks++;
          }
          assert.equal(solutions,2**Math.min(s,l));
        }
        j=e;
      }
    }
  }
}
console.log({pairs,balanced,activeRuns,checks});
