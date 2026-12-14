// node check-landing-clock.cjs
"use strict";
const assert=require("node:assert/strict");
const log=Math.log, kappa=log(2)-log(3)/2;
function step(x) {
  const v=x%2 ? 3*x+1 : x;
  assert(Number.isSafeInteger(v));
  return v/2;
}
function oddStep(x) {
  x=step(x);
  while(!(x%2)) x/=2;
  return x;
}
function experiment(N,F,U,b0,b1,q) {
  assert(q>b1-b0 && N>U && U>F);
  const counts = new Map();
  let mass=0, found=0, ok=0, hits=0, missed=0, phaseChecks=0;
  for(let x=N;x<3*N;x++) {
    let z=x, j=0, b=0, marker=null, landing=null;
    mass+=1/x;
    for(;j<4096;j++,z=step(z)){
      if(z<=F) { landing=z; break; }
      if(z%2){
        if(b>=b0 && b<=b1 && z>U) {
          let w=z, pass=true;
          for(let i=0;i<q;i++) {
            w=oddStep(w);
            if(w>U) { pass=false; break; }
          }
          if(pass){
            assert.equal(marker,null);
            marker={z,j,b}; found++;
            // exact integer inclusion for the unshifted threefold interval
            const lhs=BigInt(z)*(2n**BigInt(j));
            const low=BigInt(N)*(3n**BigInt(b));
            if(low<=lhs && lhs<3n*low) ok++;
          }
        }
        b++;
      }
    }
    if(!landing){ missed++; continue; }
    assert(landing>F/2 && landing<=F);
    if(x<2*N){
      const delta=log(landing/x)+j*log(2)-b*log(3);
      assert(delta>=-1e-10 && delta<=j/(3*F)+1e-10);
      phaseChecks++;
    }
    if(marker){
      let w=marker.z, h=0;
      while(w>F && h<4096){w=step(w);h++;}
      assert.equal(w,landing);
      assert.equal(marker.j+h,j);
    }
    hits++;
    let row=counts.get(landing);
    if(!row){row=new Map();counts.set(landing,row);}
    row.set(j,(row.get(j)||0)+1/x);
  }
  let guessed=0, local=0, l1=0;
  const L=log(N/F), s=log(3)*Math.sqrt(L)/(2*kappa**1.5), t=L/kappa;
  const phi=u=>Math.exp(-u*u/2)/Math.sqrt(2*Math.PI);
  for(const row of counts.values()){
    const p=[...row.values()].reduce((a,b)=>a+b,0)/mass;
    guessed+=Math.max(...row.values())/mass;
    let err=0;
    for(let j=0;j<=Math.max(Math.ceil(t+12*s),...row.keys());j++){
      const diff=Math.abs((row.get(j)||0)/mass-p*phi((j-t)/s)/s);
      l1+=diff;
      err=Math.max(err,diff);
    }
    local+=err;
  }
  console.log({N,F,U,b0,b1,q,found,ok,hits,missed,phaseChecks,states:counts.size,
    scaledBest:s*guessed, scaledLocal:s*local,l1});
}
experiment(2**14,128,1024,1,20,21);
experiment(2**17,256,4096,1,24,25);
experiment(2**19,512,8192,1,28,29);
