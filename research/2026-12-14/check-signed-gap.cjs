'use strict';
// Run with node check-signed-gap.cjs. BigInt checks below do not assume P.
const assert=require('node:assert/strict');
const two=k=>1n<<BigInt(k);
const three=k=>3n**BigInt(k);
const lam=Math.log2(3);
let differences=0, digits=0, paths=0, letters=0;
for(const [q,p,t] of [[29,46,4],[41,65,12],[94,149,20],[253,401,40],[306,485,64]]){
  const n=q*t;
  const L=three(n);
  // Verify t*(p-q*lambda)<1/3 without logs.
  assert(two(p*t)>L && two(3*p*t)<2n*L**3n);
  for(let variant=0;variant<3;variant++){
    const A=[0]; let v=1n, C=0n;
    for(let i=1;i<=n;i++){
      C=3n*C+two(A[i-1]); v*=3n;
      const low=Math.floor(i*lam);
      // This numerical choice is checked by exact inequalities below.
      let a=low;
      if(variant && i<n-1 && i*lam-low<0.24 && (i+variant)%3===1)a--;
      if(i===n)a=t*p;
      A.push(a);
      assert(a-A[i-1]===1||a-A[i-1]===2);
      if(i<n)assert(two(a)<v && v**3n<two(3*a+4));
      else assert(two(a)>v);
    }
    // 3^n y0 + C = 2^A_n mod 2^(A_n+1) specifies the entire cost word.
    let inv=1n;
    for(let k=1;k<=A[n];k*=2)inv=(inv*(2n-L*inv))&(two(2*k)-1n);
    const X=((two(A[n])-C)*inv)&(two(A[n]+1)-1n);
    let y=X;
    const twiceU=[2n*X];
    for(let i=1;i<=n;i++){
      const pow=two(A[i]-A[i-1]), next=3n*y+1n;
      assert.equal(next%(pow*2n),pow);
      y=next/pow;
      if(i<n)assert(X<y && y<3n*X);
      if(i%q===0 && i<n){
        assert.equal(A[i],i/q*p-1);
        twiceU.push(y);
      }
    }
    // Deliberately check the parity argument on descending examples.
    assert(y<X); paths++; letters+=n;
    const seen=new Set();
    for(let i=0;i<t;i++)for(let j=i+1;j<t;j++){
      const diff=twiceU[j]-twiceU[i];
      assert(diff<0n&&!seen.has(diff));seen.add(diff); differences++;
    }
    const ell=12;
    const residues=new Map();
    for(let j=1;j<t-1;j++){
      let word='', prev=0;
      for(let h=-ell;h<0;h++){
        const d=A[(j+1)*q+h]-A[j*q+h]-p;
        assert(Math.abs(d)<=1 && d*prev!==-1);
        prev=d;word+=String(1+d);digits++;
      }
      const residue=(twiceU[j+1]-twiceU[j])%three(ell);
      if(residues.has(word))assert.equal(residues.get(word),residue);
      residues.set(word,residue);
    }
  }
}
console.log({paths,letters,differences,digits});
// Check signed word counts over all binary pairs up to length 8 with
// prescribed allowed positions and prescribed slopes 1 or 2.
let patterns=0,pairs=0;
for(let n=1;n<=8;n++){
  for(let mask=0;mask<1<<n;mask++){
    for(const frac of [0,0.1,0.25,0.47,0.72,0.95]){
      const B=Array.from({length:n},(_,i)=>Math.ceil(i*lam+frac));
      for(const bin of [false,true]){
        const choices=[]; let used=0,edges=0;
        for(let i=0;i<n;i++){
          used+=(mask>>i)&1;
          if(i && ((mask>>(i-1))&3)===3 && (bin||B[i]-B[i-1]===1))edges++;
        }
        for(let f=mask;;f=(f-1)&mask){
          let allowed=true;
          for(let i=1;i<n;i++){
            const a=B[i]-B[i-1]+((f>>i)&1)-((f>>(i-1))&1);
            if(a<1||(bin&&a>2))allowed=false;
          }
          if(allowed)choices.push(f);
          if(!f)break;
        }
        const words=new Set();
        for(const f of choices)for(const g of choices){
          let code=0,prev=0;
          for(let i=0;i<n;i++){
            const d=((f>>i)&1)-((g>>i)&1);
            if(i&&(bin||B[i]-B[i-1]===1))assert(prev*d!==-1);
            prev=d;code=3*code+1+d;
          }
          words.add(code);pairs++;
        }
        if(!bin)assert(words.size<=3**(used-2*edges)*7**edges);
        else {
          // Compare with 3^(used-edges) * (1+sqrt(2))^edges exactly.
          let a=3**(used-edges),b=0;
          for(let j=0;j<edges;j++)[a,b]=[a+2*b,a+b];
          assert(words.size<=a||(words.size-a)**2<=2*b*b);
        }
        patterns++;
      }
    }
  }
}
console.log({patterns,pairs});
for(let k=1;k<=256;k++){
  const coeff=Array(2*k+1).fill(0);
  for(let j=0;j<k;j++){
    coeff[j]++;coeff[j+1]--;coeff[j+k]--;coeff[j+k+1]++;
  }
  assert(coeff.every((v,i)=>v===(i===0||i===2*k?1:i===k?-2:0)));
}
console.log({factorizations:256});
