"use strict";
// node check-local-dilation.cjs
const assert=require("node:assert/strict");
const rows=[
  // r, gap, width as a*alpha+b, gap endpoints, short gaps, carries
  [6,4,[-1,1],2,1,[2,3],[9]],
  [13,5,[2,-1],2,1,[3],[9,18]],
  [806,11,[-3,2],2,7,[8],[729,1215]],
  [32000000,27,[8,-5],18,7,[19],[32417901,64835802,97785144]]
];
// At all integers j<=26, floor(j*alpha) and the nearest integer
// are fixed on this interval. The distance cases are then linear.
const Q=1000000;
for(let j=0;j<=26;++j){
  assert.equal(Math.floor(j*630929/Q),Math.floor(j*630930/Q));
  assert.equal(Math.round(j*630929/Q),Math.round(j*630930/Q));
}
for(const [r,g,[a,b],left,right,short,carries] of rows){
  for(const u of [630929,630930]){
    const W=a*u+b*Q;
    const allowed=[];
    for(let j=1;j<g;j++){
      let v=j*u,h=Math.round(v/Q),step=h*Q-v;
      if(Math.abs(step)<W) allowed.push(j);
      if(short.includes(j)&&short.length===1){
        let D=0;
        assert((carries.length+1)*Math.abs(step)>=W);
        for(let c of carries){
          D=3**h*Math.floor((D+r)/2**j);
          assert.equal(c,D);
        }
      }
      if(r===6&&short.includes(j)) assert(3**h*Math.floor((9+r)/2**j)<=9);
    }
    assert.deepEqual(allowed,short);
    assert(carries.at(-1)+r<2**g);
    const l=left*u%Q,v=right*u%Q;
    assert(v-l>=W);
    for(let j=0;j<=g-2;j++){
      const z=j*u%Q;
      assert(z<=l||z>=v);
    }
  }
  console.log({r,g,short,peak:carries.at(-1)});
}
// Test (3) without using a terminal sum. Two independently chosen
// pairs with the same start sum, and prefix counts differing by at most 1.
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
const sig=[1n,1n,-1n,-1n];
const dot=L=>L.reduce((s,x,i)=>s+x*sig[i],0n);
let prefixes=0,active=0,nonuniform=0;
for(let i=3;i<100;i++)for(let j=1;j<i;j++){
  let X=[BigInt(i-1),BigInt(i+1),BigInt(i-j),BigInt(i+j)];
  assert.equal(dot(X),0n);
  let D=[0,0,0,0],A=0n,H=0,delta=0n;
  for(let k=0;k<28;k++){
    let h=Math.min(...D);
    if(Math.max(...D)-h>1)break;
    if(k){
      A=(A-delta)*(3n**BigInt(h-H));
      assert.equal(A%2n,0n);
      A/=2n;
    }
    H=h;
    delta=dot(D.map(d=>BigInt(d-H)));
    assert.equal(dot(X.map((x,z)=>x*(H===D[z]?6n:2n))),A+delta);
    prefixes++;active+=Number(A!==0n);nonuniform+=Number(delta!==0n);
    D=D.map((d,z)=>d+Number(X[z]%2n));
    X=X.map(T);
  }
}
console.log({prefixes,active,nonuniform});

// Check the operator elimination identity in Z[E]. Use formal sparse
// multiplication and a direct signed expansion of its right side.
function add(p,k,c){
  const v=(p.get(k)||0n)+c;
  if(v)p.set(k,v);else p.delete(k);
}
function factor(p,shift,sign){
  const q=new Map(p);
  for(const [e,c] of p)add(q,e+shift,c*sign);
  return q;
}
let polys=0;
for(let d=1;d<=11;d++)for(let seed=1;seed<=6;seed++){
  const L=30+seed,b=Array.from({length:d+1},(_,j)=>j*j+seed*j);
  const coeff=b.map((_,i)=>((seed>>i%3)&1)?1n:-1n);
  let G=new Map([[0,coeff[0]]]),F=[new Map([[0,1n]])];
  for(let j=1;j<=d;j++){
    G=factor(G,L*b[j],-1n);
    const next=Array.from({length:F.length+1},()=>new Map());
    for(let l=0;l<F.length;l++)for(const [e,c] of F[l]){
      add(next[l],e+L*b[j],-c);
      add(next[l+1],e,c);
    }
    F=next;
  }
  const lhs=new Map();
  for(let l=0;l<=d;l++)for(const [e,c] of F[l])
    for(let j=0;j<=d;j++)add(lhs,e+(1+l*L)*b[j],c*coeff[j]);
  assert.deepEqual(lhs,G);
  polys++;
}
// Nonconstant bounded examples for P=(1-E^a)(1-E^b). Each Y is a
// sum of two periodic sequences with a single value 1 per period.
let bounded=0;
for(let a=2;a<=11;a++)for(let b=a+1;b<=15;b++){
  const v=[0,a,b,a+b],s=[1,-1,-1,1],L=210; // 2*3*5*7, H=2
  const y=t=>Number(t%a===1)+Number(t%b===2);
  for(let t=0;t<a*b;t++)for(let j=0;j<=3;j++){
    assert.equal(v.reduce((sum,z,i)=>sum+s[i]*y(t+(1+j*L)*z),0),0);
    bounded++;
  }
}
// If the bound is dropped the prime step can fail. P=1+E-E^2.
const fib=[1n,1n];
while(fib.length<=22)fib.push(fib.at(-1)+fib.at(-2));
const err=fib[0]+fib[11]-fib[22];
assert(err!==0n&&err%11n===0n);
console.log({polys,bounded,fibonacciDefect:err.toString()});
// Extra inequalities in sections 6,7,9. D=2*alpha-1, A=1-alpha.
for(const u of [630929,630930]){
  const A=Q-u,D=2*u-Q,W=3*Q-4*u;
  assert(W===2*A-D && W<2*D && W<u);
  assert(2*D<u && D+u<900000 && A>D);
  assert(2*D<3*u && 2*D<2*Q-2*u && 2*D<3*u-Q);
  assert(9*16<2*81);
  for(let s=1;s<=2;s++)
    assert(Math.round(s*u/Q)===1);
}
assert.equal(6*100-585,15);
assert.equal(234*(600-585),6*585);
assert.equal(585*11,99*65);
assert.equal(11*(39000/65)-39000/1000-39000/6,61);
assert.equal((485-200)*77,(485-100)*57);
console.log("extra comparisons passed");
