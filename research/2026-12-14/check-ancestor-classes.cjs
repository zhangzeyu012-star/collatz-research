// node check-ancestor-classes.cjs
// Exact finite arithmetic checks only. No call to conjectural stopping-time oracles.
'use strict';
const assert=require('node:assert/strict');
const mod=(a,m)=>((a%m)+m)%m;
const T=a=>a%2?(3*a+1)/2:a/2;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
let equations=0, lifts=0, words=0, raw=0, classes=0;
// A cost letter l has probability 2^-l. At fixed cost S all words have equal
// weights. Compare the two mass differences after clearing denominators.
for(let b=1;b<=5;b++)for(let S=b;S<=12;S++){
  const p=3**b, a=2**S, F=[];
  function rec(j,c,f) {
    if(j===b){if(c===S)F.push(f);return;}
    for(let l=1;c+l+b-j-1<=S;l++)rec(j+1,c+l,f+3**j*2**(S-c-l));
  }
  rec(0,0,0);
  assert.equal(new Set(F).size,F.length);
  words+=F.length;
  for(const m of [1,3,5,9,15]){
    const pcs=new Int32Array(p), count=new Int32Array(p*m);
    for(let f of F){pcs[f%p]++;count[f%(p*m)]++;}
    let base=0;
    for(let i=0;i<p*m;i++)base+=Math.abs(count[i]*m-pcs[i%p]);
    for(let u=0;u<m;u++){
      let actual=0;
      for(let z=0;z<p*m;z++){
        let j=mod(a*z-p*u,p*m);
        actual+=Math.abs(m*count[j]-pcs[a*z%p]);
        if(count[j]) {
          for(let f of F){
            if(f%(p*m)!==j)continue;
            let root=z+2*p*m+(z%2===0?p*m:0);
            assert.equal(((a*root-f)/p)%m,u);
            raw++;
          }
        }
      }
      assert.equal(actual,base);
      equations++;
    }
  }
}
// Forward parity-prefix lifting, including shared factors of 3, q, and d.
for(let k=0;k<=7;k++)for(let q of [1,3,5,9])for(let d of [1,3,5,9,15]){
 const step=2**(k+1)*q;
 for(let a=1;a<=step;a++){
   let w=a,P=0;
   for(let i=0;i<k;i++){P+=w%2;w=T(w);}
   if(!(w%2))continue;
   classes++;
   let f=3**P*q;
   for(let j=0;j<=2*d;j++){
     let y=a+step*j;
     for(let i=0;i<k;i++)y=T(y);
     assert.equal(y,w+2*f*j);
     for(let h=0;h<d;h++){
       assert.equal(mod(y-w-2*f*h,f*d)===0,j%d===h);
       lifts++;
     }
   }
 }
}
// Test the short-word CRT construction using exact BigInt arithmetic.
function inv(a,m) {
 let x=1n,y=0n,c=a,r=m;
 while(r){let q=c/r;[c,r]=[r,c%r];[x,y]=[y,x-q*y];}
 assert.equal(c,1n);
 return mod(x,m);
}
let H=4,t0=8,t1=13,D=3**t0;
let layers=[[{P:1,F:0}]];
for(let j=0;j<t1;j++){
 const A=layers[j].flatMap(w=>[{P:w.P,F:w.F},{P:w.P*3,F:3*w.F+2**j}]);
 layers.push(A);
}
const u=5;
let y=BigInt(u),M=BigInt(2*D), p=H*H;
const small=[];
for(let t=0;t<=t0;t++)for(let w of layers[t]){
 if(w.P*8*H<2**t||mod(u*2**t-w.F,w.P))continue;
 do{p++;}while(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(a=>p%a===0));
 const m=BigInt(p)**3n;
 let v=mod(BigInt(w.F)*inv(2n**BigInt(t),m),m);
 y+=M*mod((v-y)*inv(M,m),m);
 M*=m;
 small.push({...w,t,m});
}
y+=M;
for(const w of small){
 const x=((2n**BigInt(w.t))*y-BigInt(w.F))/BigInt(w.P);
 assert.equal(x%w.m,0n);
 let z=x;
 for(let j=0;j<w.t;j++)z=z%2n?(3n*z+1n)/2n:z/2n;
 assert.equal(z,y);
}
// Check the conditional middle-word coefficient averaged over all 3-adic
// unit classes by an exact count of admissible classes for each affine word.
let mid=0,compatible=0;
for(let t=t0+1;t<=t1;t++)for(let w of layers[t]){
 if(w.P*8*H<2**t)continue;
 const f=gcd(w.P,D);
 let cnt=0;
 for(let z=1;z<D;z++)if(z%3&&mod(z*2**t-w.F,f)===0)cnt++;
 assert.ok(cnt*f<=D);
 if(cnt)compatible++;
 mid++;
}
console.log({equations,lifts,classes,raw,words,short:small.length,crtDigits:y.toString().length,mid,compatible});

// Exact least squarefree ancestors. Mark only after the trajectory was
// run through its first 1. Because T(1)=2 and T(2)=1 this suffices for y>2.
const N=250000, Y=50000;
const sqfree=new Uint8Array(N+1).fill(1),first=new Int32Array(Y+1);
for(let p=2;p*p<=N;p++)for(let r=p*p;r<=N;r+=p*p)sqfree[r]=0;
let runs=0,checks=0;
for(let x=1;x<=N;x++){
 if(!sqfree[x])continue;
 let z=x, a=[];
 for(let j=0;z!==1;j++){
   assert.ok(j<5000&&Number.isSafeInteger(3*z+1));
   if(z<=Y)a.push(z);
   z=T(z);checks++;
 }
 for(const v of a)if(!first[v])first[v]=x;
 runs++;
}
const cases=[];
for(let j=5;j<=Y;j+=2)if(j%3&&!sqfree[j]&&first[j])cases.push([j,first[j]]);
cases.sort(([a,b],[c,d])=>a*d-b*c);
assert.ok(cases.length>0);
let records=cases.slice(0,8);
for(let [j,x] of records){
  let w=x;
  for(let i=0;i<=5000&&w!==j;i++)w=T(w);
  assert.equal(w,j);
}
console.log({N,Y,runs,checks,records});


// Additional checks for the short-window and vertical exit arguments.
let mass={};
// Enumerate pair costs with final 3, keeping numerator on denominator 2^7.
function enumExit(rem,j,num){
 if(rem===3){mass[j+1]=(mass[j+1]||0)+num*2;return;}
 for(let a=2;a<=rem-3;a++)if(a!==3)enumExit(rem-a,j+1,num*(a-1));
}
enumExit(7,0,1);
assert.deepEqual(mass,{'2':6,'3':2});
let smallPrime=[],sums=0,exceptions=0,tail=0;
for(let p=2;p<=250;p++)if(!smallPrime.some(q=>p%q===0))smallPrime.push(p);
function mu(d){
 let f=1;
 for(const p of smallPrime)if(d%p===0){
   d/=p; f=-f;
   if(d%p===0)return 0;
 }
 return d===1?f:-f;
}
for(let P of [3,7,13,23]){
 const D=55;
 const ps=smallPrime.filter(p=>p<=P);
 for(let n=1;n<=N;n++){
   const factors=ps.filter(p=>n%(p*p)===0);
   const prod=factors.reduce((a,b)=>a*b,1);
   let A=0,mid=false;
   for(let d=1;d<=D;d++){
     if(prod%d===0)A+=mu(d);
     if(d>D/P&&n%(d*d)===0)mid=true;
   }
   if(prod<=D) assert.equal(A,+(prod===1));
   else {exceptions++;assert.ok(mid);}
   if(ps.every(p=>n%p!==0)&&!sqfree[n]){assert.equal(prod,1);tail++;}
   sums++;
 }
}
// Very small cutoff D can actually expose a nonempty discarded population.
console.log({mass,sums,exceptions,tail});

