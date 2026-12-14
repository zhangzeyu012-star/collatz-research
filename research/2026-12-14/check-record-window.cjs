'use strict';
const assert=require('node:assert/strict');
// Rational checks in the entropy comparison, conditional only on the
// separate certificate check-inverse-pressure.cjs for (680,10568).
assert(1000n**20000n * 10568n**12650n <
       680n**20000n * 10000n**12650n * 2n**12137n);
assert((653n**653n)**625n <
       (253n**253n * 400n**400n)**625n * 2n**(602n*653n));
assert(3n**50000n > 2n**79247n);
assert((100000n*400n-58494n*253n)*9632n*10n < 60685n*100000n*400n);
assert(2n**12137n * 1000n**20000n < 1523n**20000n);
assert(3n**15773n < 2n**25000n);
assert(60685n*36908n < 224n*10000000n);
// Compute s_i >= h when 2^h=U/V without logarithms. Check the
// overshoot, affine offset and multiplicity separately at every i.
let tests=0,hits=0;
for(const K of [7,10,13])for(const A of [1n,123456789n,(1n<<158n)+31n])
for(const [U,V] of [[3n,2n],[4n,1n],[35n,3n],[1n<<BigInt(K-1),1n]]){
  const width=1n<<BigInt(K),B=A+width;
  let l=0;
  while((1n<<BigInt(l+1))*U<=width*V)l++;
  const buckets=new Map();
  for(let x=A;x<B;x++){
    let y=x,p=1n,t=1n;
    for(let i=1;i<=100;i++){
      if(y%2n){y=3n*y+1n;p*=3n;}
      y/=2n;t*=2n;
      if(t*V<p*U)continue;
      hits++;
      assert(t*V<2n*p*U);
      const off=t*y-p*x;
      assert(off>=0n&&2n*off<=t*BigInt(i));
      if(!buckets.has(i))buckets.set(i,{p,freq:new Map(),patterns:new Map()});
      const b=buckets.get(i); assert.equal(p,b.p);
      const count=(b.freq.get(y)||0)+1;
      b.freq.set(y,count);
      assert(BigInt(count-1)*V<=U*BigInt(i));
      let state=y,code=0;
      for(let j=0;j<l;j++){
        code=code*2+Number(state%2n);
        state=state%2n?(3n*state+1n)/2n:state/2n;
      }
      if(!b.patterns.has(code))b.patterns.set(code,{r:y%(1n<<BigInt(l)),total:0});
      const cell=b.patterns.get(code);
      assert.equal(cell.r,y%(1n<<BigInt(l)));
      cell.total++;
      break;
    }
  }
  for(const [i,b] of buckets){
    const values=[...b.freq.keys()].sort((x,y)=>x<y?-1:x>y?1:0);
    assert(2n*U*(values.at(-1)-values[0])<=2n*width*V+BigInt(i)*U);
    for(const cell of b.patterns.values())
      assert(cell.total*2**l<=4*(1+i)**2*Number(width));
  }
  tests++;
}
// M_{b,e} via inverse last-bit recursion. Check the segment inequality
// independently by enumerating all starting parity classes of length n.
const peak=Array.from({length:11},()=>new Array(17).fill(1));
let previous=Array.from({length:17},(_,k)=>Uint32Array.of(k===0?1:0));
for(let b=1;b<=10;b++){
  const old=3**(b-1),q=3*old,rows=[];
  for(let e=0;e<=16;e++){
    const row=new Uint32Array(q);
    for(let y=0;y<q;y++){
      row[y]=(e?rows[e-1][2*y%q]:0)+(y%3===2?previous[e][(2*y-1)/3%old]:0);
      peak[b][e]=Math.max(peak[b][e],row[y]);
    }
    rows.push(row);
  }
  previous=rows;
}
let groups=0,pairs=0;
for(let n=2;n<=16;n++){
  const all=new Map(),cuts=new Map();
  for(let x=1;x<2**n;x+=2){
    let y=x,b=0;
    const pref=[0];
    for(let j=1;j<=n;j++){
      if(y%2){b++;y=3*y+1;}
      y/=2;pref.push(b);
    }
    if(b>10)continue;
    const r=y%3**b;
    const key=b*1e5+r;
    all.set(key,(all.get(key)||0)+1);
    for(let i=1;i<n;i++){
      const a=pref[i],e=i-a,d=b-a,k=n-i-d;
      const id=(key*17+i)*17+a;
      const count=(cuts.get(id)||0)+1;
      cuts.set(id,count);
      assert(count<=peak[a][e]*(k+1)*peak[d][k]);
      pairs++;
    }
  }
  for(let b=1;b<=Math.min(n,10);b++){
    let top=0;
    for(const [key,count] of all)if(Math.floor(key/1e5)===b)top=Math.max(top,count);
    assert.equal(top,peak[b][n-b]);
  }
  groups+=cuts.size;
}
console.log({tests,hits,groups,pairs});
// p>15773/25000, log2(2.71)-p log2(1.71)<237491/250000.
assert(271n**250000n < 2n**237491n * 100n**92270n * 171n**157730n);
let stages=0,firstFailures=0,visited=0;
for(const k of [9,12,16]){
  const X=2**k;
  for(let x=X;x<2*X;x++){
    let i=0,y=x,t=1n,p=1n;
    for(let l=k+1;l>=6;l--){
      const H=2**l;
      assert(y>=H/2&&y<H);
      // y = p/t * x + A at the start of each stage.
      const off=t*BigInt(y)-p*BigInt(x);
      assert(off>=0n&&off<=BigInt(2*(l+2))*t);
      if(4*(l+2)<H){
        assert(p*BigInt(X*2)<=t*BigInt(2*H));
      }
      stages++;
      let spent=0;
      while(y>=H/2&&spent<l){
        if(y%2){p*=3n;y=3*y+1;}
        y/=2;t*=2n;++spent;++i;
        assert(Number.isSafeInteger(y));
      }
      if(y>=H/2){firstFailures++;break;}
    }
  }
}
// Check the necessary odd-count bound of section 2, for 2^l >= 64.
for(let l=6;l<=16;l++){
  const H=2**l;
  for(let x=H/2;x<H;x++){
    let y=x,p=1;
    for(let j=0;j<l;j++){
      if(y%2){y=3*y+1;p*=3;}
      y/=2;
    }
    if(y>=H/2)assert(4*p>=H);
    ++visited;
  }
}
console.log({stages,firstFailures,visited});
