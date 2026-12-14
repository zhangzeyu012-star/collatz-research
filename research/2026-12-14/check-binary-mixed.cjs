'use strict';
const assert=require('node:assert/strict');
const Q=10n**23n;
const ceil=(n,d)=>(n+d-1n)/d;
function ln(a){
  const k=BigInt(a.toString(2).length-1),b=1n<<k;
  function unit(a,b){
    let x=a-b,y=a+b,p=x*x,q=y*y,s=0n;
    for(let i=1n;i<=61n;i+=2n){s+=2n*Q*x/(y*i);x*=p;y*=q;}
    return s;
  }
  const low=k*unit(2n,1n)+unit(a,b);
  return [low,low+32n*(k+1n)];
}
const [l3]=ln(3n);
function rate(a,d){return Number(ceil(10000000n*ln(a)[1],l3*BigInt(d)))/1e7;}
// Return intervals for z -> z-log_2(3/2) mod 1.
function blocks(q1,q2){
  const count=Math.max(q1,q2);
  let p=1n,b=1n;
  const rows=[];
  for(let i=1;i<=count;i++){
    p*=3n;b*=2n;let h=1;
    if(p>=2n*b){b*=2n;h++;}
    rows.push({i,h,p,b});
  }
  // Interval [0, {q1*beta} + (1-{q2*beta})).
  const x=rows[q1-1],y=rows[q2-1],P=x.p*2n*y.b,D=x.b*y.p;
  assert(P>D&&P<2n*D);
  const cuts=[{p:1n,b:1n},{p:P,b:D}];
  for(const r of rows){
    if(r.p*D<P*r.b)cuts.push({p:r.p,b:r.b});
    const num=P*r.p,den=D*r.b;
    if(num>2n*den&&num<4n*den&&num*D<2n*den*P)cuts.push({p:num,b:2n*den});
  }
  cuts.sort((a,b)=>a.p*b.b<b.p*a.b?-1:a.p*b.b>b.p*a.b?1:0);
  const strings=new Set();
  for(let i=1;i<cuts.length;i++){
    const l=cuts[i-1],r=cuts[i];if(l.p*r.b===r.p*l.b)continue;
    const z=l.p+r.p,w=l.b+r.b;
    let prev=0,s='',hit=false;
    for(const a of rows){
      const plus=z*a.b<w*a.p?1:0;
      const h=a.h+plus-prev;assert(h===1||h===2);s+=h;prev=plus;
      if((z*a.b<<BigInt(plus))*D<w*a.p*P){hit=true;break;}
    }
    assert(hit);strings.add(s);
  }
  return [...strings];
}
function E4(s){
  let a=1n,b=1n,c=1n;
  for(const i of s.slice(0,-1)){
    const z=a+4n*b+c;
    if(i==='1')[a,b,c]=[a,a+b,z];else[a,b,c]=[z,b+c,c];
  }
  return rate(a+4n*b+c,s.length);
}
function E6(s){
  const d=s.length,L=Math.max(128,3*d+8);
  let v=new Float64Array((2*L+1)*16),w=v.slice(),power=0n;
  const comb=[[1],[1,1],[1,2,1],[1,3,3,1]];
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)v[16*L+4*i+j]=comb[3][i]*comb[3][j];
  let r=0;
  for(let t=0;t<d;t++){
    const h=+s[t],div=2**h,last=t===d-1;
    const nr=Math.floor((3*r+3)/div);
    assert(nr<L);w.fill(0,(L-nr)*16,(L+nr+1)*16);
    for(let k=-r;k<=r;k++)for(let i=0;i<4;i++)for(let j=0;j<4;j++){
      const m=v[(k+L)*16+4*i+j],c=(3*k+i-j)/div;
      if(!m||!Number.isInteger(c))continue;
      const pos=(c+L)*16;
      if(last)w[pos]+=m;
      else if(h===1){
        for(let a=i;a<=3;a++)for(let b=j;b<=3;b++)
          w[pos+4*a+b]+=m*comb[3-i][a-i]*comb[3-j][b-j];
      }else{
        for(let a=0;a<=i;a++)for(let b=0;b<=j;b++)
          w[pos+4*a+b]+=m*comb[i][a]*comb[j][b];
      }
    }
    let mx=0;
    for(let i=(L-nr)*16;i<(L+nr+1)*16;i++)mx=Math.max(mx,w[i]);
    assert(mx<2**52);
    if(mx>=2**40){
      power+=8n;
      for(let i=(L-nr)*16;i<(L+nr+1)*16;i++)w[i]=Math.ceil(w[i]/256);
    }
    [v,w]=[w,v];r=nr;
  }
  let total=0n;for(let i=(L-r)*16;i<(L+r+1)*16;i++)total+=BigInt(v[i]);
  return rate(total<<power,d);
}
const scale=36n,unit=1n<<scale;
function pw(z){
  if(z<=1n)return z*unit;
  const x=(z**13n)<<(scale*5n);
  let y=1n<<ceil(BigInt(x.toString(2).length),5n);
  for(;;){
    const v=(4n*y+x/(y**4n))/5n;
    if(v>=y)break;
    y=v;
  }
  if(y**5n<x)y++;
  assert(y**5n>=x);return y;
}
function Rp(s){
  const d=s.length,u=Array(d).fill(0n);
  let total=0n;
  // u[t] counts both signs at a nonzero t, with weights rounded up.
  const store=new Map();
  function price(z){
    if(!store.has(z))store.set(z,pw(z));
    return store.get(z);
  }
  function inc(x,y){return (x*y+unit-1n)>>scale;}
  for(let t=-1;t<d;t++){
    const mass=t<0?unit:u[t];
    if(t===d-1){total+=mass;break;}
    u[t+1]+=t<0?2n*unit:mass;
    let a=t<0||s[t]==='2'?1n:0n,b=t<0||s[t]==='1'?1n:0n;
    for(let i=t+1;i<d-1;i++){
      const q=s[i]==='1'?a:b;
      u[i+1]+=2n*inc(mass,price(q));
      if(s[i]==='1')b+=a;else a+=b;
    }
    total+=inc(mass,price(a+b));
  }
  return rate(ceil(total,unit),d);
}
if(require.main===module){
  const v=blocks(665,971);
  assert.deepEqual(v.map(s=>s.length).sort(),[665,971]);
  const words=d=>d===1?v:words(d-1).flatMap(a=>v.map(b=>a+b));
  const A=Math.max(...words(8).map(E4)),B=Math.max(...words(2).map(E6)),C=Math.max(...v.map(Rp));
  console.log({A,B,C});
  assert(A<=1.005331&&B<=1.677730&&C<=1.172987);
  // (15A+3B+5C)/78 plus 4/3 * log_3(2) times the exceptional-bit cost.
  const [l2,l2hi]=ln(2n);
  // H_2(1e-6) < 22e-6, H_2(2e-6)<42e-6 by log_2 e < 1.5
  assert(3n*l2>2n*Q&&1000000<2**20);
  const sigma=ceil(1000000n*Q,10000n*l2); // log_2(1.0001)
  const numerator=15n*1005331n+3n*1677730n+5n*1172987n;
  const loss=ceil(104n*l2hi*(sigma+22n+42n+8n),l3);
  assert(numerator+loss<78n*333250n);
  console.log({sigmaPPM:Number(sigma),exponentUpper:Number(numerator+loss)/78000000});
}
module.exports={blocks,E4,E6,rate,Rp};
