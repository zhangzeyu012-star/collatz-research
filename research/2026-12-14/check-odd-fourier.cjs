'use strict';
// Finite-block fourth moments. All phases are represented by powers of 2.
const assert=require('node:assert/strict');
const S=10n**18n;
function logBound(a,b=1n){
  a=BigInt(a); b=BigInt(b); assert(a>=b&&b>0n);
  let k=0n;
  while(a>2n*b){b*=2n;k++;}
  const n=a-b,d=a+b,N=n*n,D=d*d;
  let s=0n,r=n,z=d;
  for(let j=1n;j<=51n;j+=2n){s+=2n*S*r/(j*z);r*=N;z*=D;}
  // 26 floors plus Taylor tail <1 unit even at 1/3
  assert(3n*S<3n**53n);
  if(!k)return [s,s+27n];
  const [l,u]=logBound(2);
  return [s+k*l,s+27n+k*u];
}
const [ln2]=logBound(2),[ln3]=logBound(3);
const up=(a,b)=>(a+b-1n)/b;
function norm(a,b=1n){
  while(a>=2n*b)b*=2n;
  while(a<b)a*=2n;
  return [a,b];
}
function cmp([a,b],[c,d]){return a*d<c*b?-1:a*d===c*b?0:1;}
function energy(counts){
  const m=counts.length,ind=[];
  let n=0;
  counts.forEach((x,i)=>{if(x)ind.push(i);n+=x;});
  assert(Number.isSafeInteger(n)&&n*n<=Number.MAX_SAFE_INTEGER);
  const pairs=new Float64Array(m);
  for(let i of ind)for(let j of ind)pairs[(i+j)%m]+=counts[i]*counts[j];
  let e=0n;
  for(let v of pairs)e+=BigInt(v)**2n;
  return e;
}
function moment([x,y],d,R,Q,bin){
  const m=3**d,c=new Float64Array(m);
  let p=x,q=y,bs=0;
  const heights=[],base=[];
  for(let i=0;i<d;i++){
    let h=0;while(p*Q*(2n**BigInt(h+1))<q*R)h++;
    heights.push(h);base.push(bs);
    p*=2n;q*=3n;bs++;
    if(p<q){p*=2n;bs++;}
    assert(p>q&&p<2n*q);
  }
  function visit(i,last,res){
    if(i===d){c[res]++;return;}
    for(let f=0;f<=heights[i];f++){
      const b=base[i]+f;
      if(i&&(b<=last||bin&&b>last+2))continue;
      const v=3*res+2**b;
      assert(Number.isSafeInteger(v));
      visit(i+1,b,v%m);
    }
  }
  visit(0,0,0);
  return energy(c);
}
function exponent(r,q,d,bin=false){
  const R=BigInt(r),Q=BigInt(q),points=[[1n,1n],[2n,1n]];
  for(let i=0n;i<BigInt(d);i++){
    points.push(norm(3n**i),norm(3n**i*R,Q));
  }
  points.sort(cmp);
  let total=0n;
  for(let i=1;i<points.length;i++){
    const [a,b]=points[i-1],[c,e]=points[i];
    if(a*e===b*c)continue;
    const en=moment([a+c,b+e],d,R,Q,bin);
    total+=logBound(c*b,a*e)[1]*logBound(en)[1];
  }
  const u=up(total*1000000n,ln2*ln3*BigInt(3*d));
  console.log({R:r/q,d,bin,upper:Number(u)/1e6});
  return u;
}
for(const bin of [false,true]){
  const c=new Float64Array(27);
  for(let a=0;a<=1;a++)for(let b=0;b<=2;b++)for(let z=0;z<=1;z++){
    if(b<a||b>z+1||bin&&(b>a+1||z>b))continue;
    c[(9*2**a+6*2**b+8*2**z)%27]++;
  }
  assert.equal(energy(c),bin?90n:258n);
}
function zigzag(d){
  // For phases immediately to the right of each break, the i-th base
  // exponent is ceil(i log_2(3)-phase). Its value changes by -1 on crossing.
  const br=[],base=[0];
  let p=1n,q=1n;
  for(let i=1;i<d;i++){
    p*=3n;q*=2n;
    let h=1;
    if(p>2n*q){q*=2n;h++;}
    br.push([[p,q],i]);
    base.push((i===1?1:0)+base.at(-1)+h);
  }
  br.sort((a,b)=>cmp(a[0],b[0]));
  let high=0n;
  for(let j=0;j<d;j++){
    if(j)base[br[j-1][1]]--;
    let a=1n,b=1n,c=1n;
    for(let i=1;i<d;i++){
      const h=base[i]-base[i-1],z=a+4n*b+c;
      assert(h===1||h===2);
      if(h===1)[a,b,c]=[a,a+b,z];else [a,b,c]=[z,b+c,c];
    }
    const n=a+4n*b+c;if(n>high)high=n;
  }
  const u=up(logBound(high)[1]*1000000n,3n*BigInt(d)*ln3);
  console.log({d,zigzag:Number(u)/1e6});
  return u;
}
assert(zigzag(1024)<=335323n);
for(const [r,cap] of [[5,526753],[6,592307],[7,641842],[8,699759],[10,760784],[12,807293],[16,874066]])
  assert(exponent(r,1,r<=7?10:8)<=BigInt(cap));
const l2hi=logBound(2)[1],l3hi=logBound(3)[1];
const gHi=up(2n*l3hi*S,ln2)-3n*S;
const jHi=2n*S-ln3*S/l2hi;
const free=jHi*logBound(15)[1]+gHi*logBound(6)[1];
assert(up(free*1000000n,3n*S*ln3)<=433398n);
assert(up((free+gHi*logBound(258,90)[1])*1000000n,3n*S*ln3)<=487696n);
assert(6n*639n**4n>1000n**4n);
assert(4n*logBound(1639,1000)[1]*5n<9n*ln3);
for(let X=23;X<12023;X+=12){
  const a=[4*X+5,2*X-5,2*X-3,X],b=[3*X+4,(3*X-7)/2,3*X-4,(3*X+1)/2];
  const w=[1,2,-2,-4],z=[4,8,-4,-8];
  const dot=(x,y)=>x.reduce((v,t,i)=>v+t*y[i],0);
  assert.equal(dot(a,w),1);assert.equal(dot(b,z),0);
  for(let i=0;i<4;i++){
    assert(a[i]%3&&a[i]%2&&b[i]%2&&b[i]>=X&&b[i]<=4*X+5);
    assert.equal((3*a[i]+1)*w[i],z[i]*b[i]);
  }
}
