'use strict';
// Q rotation cells use exact rational numbers 2^z. No numerical phase comparisons.
const assert=require('node:assert/strict');
const scale=10n**20n,up=(x,y)=>(x+y-1n)/y;
function unit(a,b){
  assert(a>=b&&a<=2n*b);
  const x=a-b,y=a+b;
  let v=x,w=y,l=0n;
  for(let i=1n;i<=51n;i+=2n){l+=scale*v*2n/(i*w);v*=x*x;w*=y*y;}
  assert(3n*scale<3n**53n);return [l,l+27n];
}
const [l2,h2]=unit(2n,1n),l3=l2+unit(3n,2n)[0];
function loghi(x,y=1n){
  assert(x>=y);let k=0n;
  while(x>2n*y){y*=2n;k++;}
  return k*h2+unit(x,y)[1];
}
const cmp=([a,b],[c,d])=>a*d>b*c?1:a*d<b*c?-1:0;
const norm=([a,b])=>{while(a>=2n*b)b*=2n;return [a,b];};
const mul=([a,b],[c,d])=>[a*c,b*d];
const W=[3257n,2000n],J=mul(W,[9n,8n]),beta=[3n,2n];
assert(cmp(J,[2n,1n])<0);
const cuts=[J,[2n,1n]];
for(let i=0;i<=12;i++)for(const t of [[1n,1n],W,J,beta]){
  const z=norm(mul(t,[3n**BigInt(i),1n]));
  if(cmp(z,J)>0)cuts.push(z);
}
cuts.sort(cmp);
const groups=new Map();
for(let i=1;i<cuts.length;i++){
  const [a,b]=cuts[i-1],[c,d]=cuts[i];if(a*d===c*b)continue;
  let z=[a+c,b+d],s='',f='';
  do{
    assert(s.length<12);
    f+=cmp(z,W)<0?'1':'0';
    const h=cmp(z,beta)>=0?1:2;
    s+=h;z=mul(z,[1n<<BigInt(h),3n]);
  }while(cmp(z,J)<0);
  const key=s+'/'+f;
  groups.set(key,(groups.get(key)||0n)+up(scale*loghi(c*b,a*d),l2));
}
function powerUpper(v){
  const z=BigInt(v)**13n*scale**5n;
  let l=0n,r=1n;
  while(r**5n<z)r*=2n;
  while(r-l>1n){const t=(r+l)/2n;if(t**5n>=z)r=t;else l=t;}
  return r;
}
function costs(key){
  const [s,f]=key.split('/'),d=s.length;
  const m=3**d,arr=[];
  function walk(i,x,B,C){
    if(i===d){arr.push((C%m+m)%m);return;}
    for(let y=0;y<=Number(f[i+1]||0);y++){
      const a=Number(s[i])+y-x;
      if(a<1)continue;
      const c=(2**(a+a%2)-7)/3;
      assert([1,2,3].includes(a)&&Number.isSafeInteger(C*3+2**B*c));
      walk(i+1,y,B+a,C*3+2**B*c);
    }
  }
  walk(0,0,0,0);
  assert(arr.length<=288);
  const r=new Uint32Array(m),t=new Uint32Array(m);
  for(const a of arr)for(const b of arr){
    r[(a-b+m)%m]++;
    for(const c of arr)t[(a+b+c)%m]++;
  }
  const square=a=>a.reduce((s,x)=>x?s+BigInt(x)**2n:s,0n);
  const mem=new Map();let R=0n;
  for(const v of r)if(v){if(!mem.has(v))mem.set(v,powerUpper(v));R+=mem.get(v);}
  const A=square(r),B=square(t);
  console.log(key,arr.length,String(A),String(B),Number(R)/1e20);
  return [loghi(A),loghi(B),loghi(R,scale)];
}
const totals=[0n,0n,0n];let length=0n;
for(const [k,f] of groups){
  const v=costs(k);
  length+=BigInt(k.split('/')[0].length)*f;
  for(let i=0;i<3;i++)totals[i]+=up(f*v[i],l3);
}
assert(groups.size===3&&length>=scale&&length<scale+100000n);
const [A,B,C]=totals;
const baseQ=up(15n*A+3n*B+5n*C,78n);
const baseS=up(scale*(15n*1005331n+3n*1677730n+5n*1172987n),78000000n);
// units in the next two displays are parts per million of bits per odd step
const sigma=up(scale*1000000n,l2*10000n);
const maskS=22n+8n+42n+up(sigma*loghi(3n),l2);
const maskQ=22n+8n+24n;
const upper=(base,mask)=>base+up(4n*scale*h2*mask,3000000n*l3);
for(const [name,base,mask] of [['S',baseS,maskS],['Q',baseQ,maskQ]]){
  const v=upper(base,mask);
  assert(v*100000n<33332n*scale);
  console.log(name,Number(base)/1e20,String(mask),Number(v)/1e20);
}
