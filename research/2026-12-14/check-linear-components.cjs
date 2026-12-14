'use strict';
const assert=require('node:assert/strict');
// At the unique maximum split a word into a reversed positive meander
// and a negative meander. A[j]=3^j E[M_j^-1; all positive prefixes].
// B[j]=2^j P(all negative prefixes).
function constants(n){
  const a=[1n],b=[1n],A=[1n],B=[1n],powers=[1n];
  let two=1n;
  for(let j=1;j<=n;j++){
    powers.push(powers[j-1]*3n);two*=2n;
    let x=0n,y=0n;
    for(let d=j;d>=0;d--){
      a[d]=powers[d]>two?3n*(a[d]||0n)+(a[d-1]||0n):0n;
      b[d]=powers[d]<two?(b[d]||0n)+(b[d-1]||0n):0n;
      x+=a[d];y+=b[d];
    }
    A.push(x);B.push(y);
  }
  function numerator(k){
    let res=0n;
    for(let j=0;j<=k;j++)res+=A[j]*B[k-j]*powers[k-j]*(1n<<BigInt(j));
    return res;
  }
  for(let k=0;k<=16;k++){
    let acc=0n;
    for(let w=0;w<2**k;w++){
      let j0=0,d0=0,d=0;
      for(let j=1;j<=k;j++){
        d+=(w>>(j-1))&1;
        if(powers[d-d0]>(1n<<BigInt(j-j0))){d0=d;j0=j;}
      }
      acc+=powers[k-d0]*(1n<<BigInt(j0));
    }
    assert.equal(acc,numerator(k));
  }
  // q = (1+sqrt(3))/(2sqrt(2)) < 966/1000.
  assert((4n*966n**2n-2n*1000n**2n)**2n>3n*1000n**4n);
  const D=10n**19n,err=D*966n**BigInt(n+1)/(34n*1000n**BigInt(n))+1n;
  const R=D*numerator(n)/(6n**BigInt(n)),Z=D*B[n]/two;
  assert(R-err>=5929826001101895998n&&R+1n<=5929826001101896000n);
  const fmt=x=>'0.'+x.toString().padStart(19,'0');
  console.log('r in',fmt(R-err),fmt(R+1n),'b in',fmt(Z-err),fmt(Z+1n));
}
constants(1600);
const T=x=>x%2?(3*x+1)/2:x/2;
// Enumerate connected components at height N via directed exit labels.
function graph(n){
  const label=new Int32Array(n+1),mass=new Int32Array(2*n+1);
  for(let i=1;i<=n;i++){
    if(label[i])continue;
    const path=[];
    let x=i;
    while(x<=n&&!label[x]){label[x]=-1;path.push(x);x=T(x);}
    let exit=x;
    if(x<=n){
      exit=label[x];
      if(exit===-1)exit=path.slice(path.indexOf(x)).reduce((a,b)=>Math.min(a,b));
    }
    for(const y of path)label[y]=exit;
  }
  for(let i=1;i<=n;i++){
    mass[label[i]]++;
    assert.equal(label[i],T(i)<=n?label[T(i)]:T(i));
  }
  const hist=new Map();
  let largest=0,cycles=0,total=0,count=0,large=0;
  const cutoff=Math.ceil(Math.sqrt(n));
  for(let i=1;i<mass.length;i++)if(mass[i]){
    count++;total+=mass[i];if(mass[i]>=cutoff)large+=mass[i];
    if(i<=n)cycles++;
    if(i!==1)largest=Math.max(largest,mass[i]);
    hist.set(mass[i],1+(hist.get(mass[i])||0));
  }
  assert.equal(total,n);
  assert.equal(count,cycles+Math.floor((n+1)/2)-Math.floor((Math.floor((2*n-1)/3)+1)/2));
  console.log({n,root:mass[1],largest,count,cycles,cutoff,large,hist:[1,2,3,4,5].map(s=>hist.get(s)||0)});
}
for(const j of [10,14,18,20,22])graph(2**j);

// For an exact component of size s, it is enough to inspect s+1
// generations (a chain of s+1 must be ruled out).
function gcd(a,b){return b?gcd(b,a%b):a;}
function micro(s){
  const h=s+1,M=3**h,P=2**h;
  let count=0;
  for(let x=2;x<M;x+=3){
    const cuts=[P,P];
    function visit(y,l,ratio,cut){
      if(l===h)return;
      if(ratio>2*P){
        const m=ratio/2;
        cuts.push(Math.min(cut,m));visit(2*y,l+1,m,Math.min(cut,m));
      }
      if(y%3===2){
        const m=ratio*3/2;
        cuts.push(Math.min(cut,m));visit((2*y-1)/3,l+1,m,Math.min(cut,m));
      }
    }
    visit(x,0,P,2*P);
    cuts.sort((a,b)=>b-a);
    if(cuts.length>s)count+=cuts[s-1]-cuts[s];
  }
  assert(Number.isSafeInteger(count));
  const g=gcd(count,P*M);
  return [count/g,P*M/g];
}
for(let s=1;s<=11;s++)console.log(s,micro(s));

// Fixed graph, count by iterating the reverse relations from each exit,
// then independently by the forward first-exit paths.
let checks=0,early=0;
for(let n=2;n<=512;n++){
  const bound=Math.floor((3*n+1)/2);
  const out=new Int32Array(bound+1),seen=new Int32Array(n+1);
  for(let x=1;x<=n;x++){
    let y=x;
    while(y<=n&&seen[y]!==x){seen[y]=x;y=T(y);}
    if(y>n)out[y]++;
  }
  for(let y=n+1;y<=bound;y++){
    const todo=[[y,0]];
    let count=0;
    while(todo.length){
      const [v,j]=todo.pop();
      if(j)count++;
      if(2*v<=n)todo.push([2*v,j+1]);
      if(v%3===2&&(2*v-1)/3<=n)todo.push([(2*v-1)/3,j+1]);
    }
    assert.equal(count,out[y]);checks++;early+=count;
  }
}
console.log({checks,early});
