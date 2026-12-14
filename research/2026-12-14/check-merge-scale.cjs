// Exact examples of simultaneous merging. BigInt only for the orbits,
// congruences, slopes, and interval comparisons.
'use strict';
const assert=require('node:assert/strict');
const two=n=>1n<<BigInt(n),three=n=>3n**BigInt(n);
const mod=(x,m)=>(x%m+m)%m;
function inv(x,m){
  if(m===1n)return 0n;
  let a=x,b=m,u=1n,v=0n;
  while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}
  assert.equal(a,1n);
  return mod(u,m);
}
const T=x=>(x%2n?3n*x+1n:x)/2n;
function test(d,a,b,input,output,block=3,compact=false){
  const n=a+block*d,r3=three(b);
  const actualInput=mod(BigInt(input),two(a)),actualOutput=mod(BigInt(output),two(a));
  let u=actualInput,A=0n,o=0;
  for(let i=0;i<a;i++){
    if(u%2n){A=3n*A+two(i);o++;}
    u=T(u);
  }
  const D=d+o,B=three(D),mod3=B*r3,den=two(n),invDen=inv(den,mod3);
  // Pigeonhole the hub class. Keep each affine constant to recover
  // every input corresponding to the most frequent class.
  let total=0,largest=0,hub=0n,kept=0;
  const groups=new Map();
  function visit(i,left,C){
    if(i===n){
      assert.equal(left,0);total++;
      // For fixed modulus, also test the narrower cluster construction.
      if(compact && C>6n*den)return;
      kept++;
      const z=mod((C-B)*invDen,mod3);
      if(!groups.has(z))groups.set(z,[]);
      const g=groups.get(z);g.push(C);
      if(g.length>largest){largest=g.length;hub=z;}
      return;
    }
    if(n-i>left)visit(i+1,left,C);
    if(left>0)visit(i+1,left-1,3n*C+two(i));
  }
  visit(a,d,A);
  assert(BigInt(largest)*mod3>=BigInt(kept));
  // Compact examples allow a wider range of slopes for shorter orbits.
  const low=compact?200n:209n,high=compact?300n:211n;
  let k=b,h=0;
  for(;;k++){
    const f=three(D+k);
    while(200n*f>=high*two(n+k+h))h++;
    if(200n*f>low*two(n+k+h))break;
    assert(k<1000);
  }
  const mod2=two(h+k+a);
  const r=mod((actualOutput+1n)*inv(three(k),two(a)),two(a));
  const z2=mod(two(h)*(two(k)*r-1n),mod2);
  let z=hub+mod3*mod((z2-hub)*inv(mod3,mod2),mod2);
  const spacing=three(k)*mod3*two(a),X=(compact?4n:128n)*spacing;
  const yOf=t=>three(k)*(t/two(h)+1n)/two(k)-1n;
  const lo=compact?160n:107n,hi=compact?190n:109n;
  const shift=(lo*X-100n*yOf(z))/(100n*spacing)+1n;
  z+=shift*mod2*mod3;
  const y=yOf(z);
  assert(y*100n>lo*X && y*100n<hi*X);
  assert.equal(y%two(a),actualOutput);assert.equal(y%r3,r3-1n);
  const seen=new Set();
  let min=y,max=0n;
  for(const C of groups.get(hub)){
    const x=(den*z-C)/B;
    assert.equal(B*x+C,den*z);
    assert(x>X&&x<y);if(!compact)assert(100n*x<105n*X);
    assert(!seen.has(x));seen.add(x);
    assert.equal(x%two(a),actualInput);assert.equal(x%r3,r3-1n);
    if(x<min)min=x;if(x>max)max=x;
    let t=x;
    for(let i=0;i<n;i++)t=T(t);
    assert.equal(t,z);
    for(let i=0;i<h+k;i++){
      assert.equal(t%2n,i<h?0n:1n);t=T(t);
    }
    assert.equal(t,y);
  }
  if(compact)assert((max-min)*B<=6n*den);
  console.log({d,a,b,input,output,n,k,h,steps:n+h+k,total,kept,largest,
    X:String(X),min:String(min),max:String(max),hub:String(z),y:String(y)});
}
test(5,0,0,0,0);
test(6,3,1,-1,-1);
test(7,5,2,0,0);
test(8,4,2,11,11);
test(5,0,0,0,0,3,true);
test(10,0,0,0,0,2,true);
