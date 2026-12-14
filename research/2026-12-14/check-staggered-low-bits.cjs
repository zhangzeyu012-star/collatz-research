// node check-staggered-low-bits.cjs
'use strict';
const assert=require("node:assert/strict");
const T=x=>x%2n===0n?x/2n:(3n*x+1n)/2n;
let states=0,pairs=0;
const starts=[[0,0,1],[2,1,1],[2,5,1],[5,4,5],[8,7,7],[9,4,1]];
for(const f of [0n,1n,3n,6n]){
  for(let t=0;t<13;t++){
    for(let residue=0;residue<2**t;residue++){
      const read=[];
      for(const [p,e,c] of starts){
        if(p>t) continue;
        function evolve(v){
          const U=BigInt(residue)+(BigInt(v)<<BigInt(t));
          let x=BigInt(c)*3n**BigInt(e)*(7n*U+f)/(7n<<BigInt(p));
          let odd=0;
          for(let j=p;j<t;j++){
            odd+=Number(x%2n); x=T(x);
          }
          return {x,odd};
        }
        const v=evolve(0),w=evolve(1),q=evolve(17);
        assert.equal(v.odd,w.odd);assert.equal(v.odd,q.odd);
        const slope=BigInt(c)*3n**BigInt(e+v.odd);
        assert.equal(w.x-v.x,slope);assert.equal(q.x-v.x,17n*slope);
        assert.notEqual(v.x%2n,w.x%2n);
        for(const old of read){
          assert.equal(old.slope*v.x-slope*old.v.x,old.slope*q.x-slope*old.q.x);
          const layer=(e+v.odd)-(old.e+old.v.odd);
          assert.equal(slope*BigInt(old.c)*3n**BigInt(Math.max(0,-layer)),
                       old.slope*BigInt(c)*3n**BigInt(Math.max(0,layer)));
          pairs++;
        }
        states++;
        read.push({v,q,c,e,slope});
      }
    }
  }
}
console.log({states,pairs});
