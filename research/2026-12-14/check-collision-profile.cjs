'use strict';
const assert=require('node:assert/strict');
const B=10,E=10,mod=(a,n)=>(a%n+n)%n;
// Compute z = (2/3)^b (y+1) modulo Z_3 via the numerator
// c=2^b(y+1) modulo 3^b. Triadic c/3^b is read modulo integers.
let prev=Array.from({length:E+1},(_,e)=>Uint32Array.of(e?0:1));
let tested=0,words=0,extensions=0;
for(let b=1;b<=B;b++){
  const q=3**b;
  const tab=Array.from({length:E+1},()=>new Uint32Array(q));
  for(let e=0;e<=E;e++){
    const byInput=new Uint32Array(q),byShift=new Uint32Array(q);
    for(let y=0;y<q;y++){
      if(y%3===2)tab[e][y]=prev[e][(2*y-1)/3%(q/3)];
      if(e)tab[e][y]+=tab[e-1][2*y%q];
    }
    for(let x=1;x<2**(b+e);x+=2){
      let y=x,d=0,j=0,A=0,D=0,bits=0;
      for(let i=0;i<b+e;i++){
        if(y%2){bits+=2**i;y=(3*y+1)/2; d++;}
        else {
          if(d<=b)A+=2**(d+j)*3**(b-d);
          j++;D=d;y/=2;
        }
      }
      if(d!==b)continue;
      ++words;
      const c=(y+1)*2**b%q;
      assert.equal(A%q,2**e*c%q);
      let l=c,h=b;
      while(h>0&&l%3===0){h--;l/=3;}
      assert(D>=h);
      assert(4**(D-h)<=2**e*3**(D-h));
      if(D===b&&h<b){
        // For the canonical minimal t at level h use the formal extension
        // of b-h bits. Rebuild the real prefix from the recovered x.
        const q0=3**h;
        let t=l;
        for(let i=0;i<h;i++)t=t%2?(t+q0)/2:t/2;
        while(t<2)t+=q0;
        const numer=2**(h+e)*t*3**(b-h)-A;
        assert.equal(numer%q,0);
        let a=numer/q-1,odd=0;
        assert(a>0&&a%2===1);
        for(let i=0;i<h+e;i++){
          assert.equal(a%2,(bits>>i)&1);
          if(a%2){a=(3*a+1)/2;odd++;}else a/=2;
        }
        assert(t<=a+1&&a+1<=3**(odd-h)*t);
        extensions++;
      }
      byInput[y%q]++;
      byShift[c]++;
    }
    assert.deepEqual(byInput,tab[e]);
    const minusOne=tab[e][q-1];
    const inv4=(q%4===1?q-1:3*q-1)/4;
    if(b>=2){
      assert.equal(tab[e][inv4],(e>=1?prev[e-1][q/3-1]:0)+(e>=2?tab[e-2][q-1]:0));
      for(let y=0;y<q/3;y++){
        const lift=mod(2**(b-1)*(y+1),q/3)*3;
        assert(byShift[lift]>=prev[e][y]);
      }
    }
    if(4**b>2**e*3**b)assert.equal(minusOne,prev[e][q/3-1]);
    tested++;
  }
  console.log('b',b,'peak multiplicity at e=0..10',tab.map(v=>v.reduce((a,t)=>Math.max(a,t),0)).join(' '));
  prev=tab;
}
console.log({tested,words,extensions});
