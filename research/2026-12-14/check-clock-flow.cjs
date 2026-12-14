// node check-clock-flow.cjs
// Exhaust finite arrow duality. Deterministic integer orbit samples are separate.
const assert=require('node:assert/strict');
let seed=0xa711be3;
function rnd(){
  seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;
  return seed>>>0;
}
function randomBits(b){
  let x=0n;
  for(let i=0;i<b;i+=32)x=(x<<32n)+BigInt(rnd());
  return x&((1n<<BigInt(b))-1n);
}
const step=x=>(x&1n)?(3n*x+1n)>>1n:x>>1n;
const B=14n,base=1n<<B;
const shift=[],coef=[];
for(let i=0n;i<base;i++){
  let x=i,m=1n;
  for(let j=0n;j<B;j++){if(x&1n)m*=3n;x=step(x);}
  shift.push(x);coef.push(m);
}
const cache=new Map([[1n,0]]);
function first(x){
  let k=0;
  while(x>=base){
    const r=Number(x&(base-1n));
    x=(x>>B)*coef[r]+shift[r];k+=Number(B);
    assert.ok(k<1000000);
  }
  const path=[];
  while(!cache.has(x)){path.push(x);x=step(x);assert.ok(path.length<1e6);}
  let h=cache.get(x);while(path.length)cache.set(path.pop(),++h);
  return k+h;
}

let inequalities=0;
for(let code=0;code<1<<15;code++){
  const forward=[];
  for(let j=0;j<3;j++){
    const row=new Map();
    for(let t=-2;t<=2;t++)row.set(2*t+j%2,(code>>(5*j+t+2))&1?1:-1);
    forward.push(row);
  }
  for(let x=-2;x<=2;x+=2)for(let y=-2;y<=2;y+=2){
    let v=x,u=y;
    for(let j=0;j<3;j++){
      assert.ok(forward[j].has(v));v+=forward[j].get(v);
      assert.ok(forward[2-j].has(u));u-=forward[2-j].get(u);
    }
    assert.equal(v<y,x<u);inequalities++;
  }
}
console.log({inequalities});
const a=Math.log(2),b=Math.log(3),kappa=a-b/2,sigma=b/(2*kappa);
const rounded=x=>Number(x.toFixed(5));
function sample(bits,num){
  const X=1n<<BigInt(bits), N=bits*a/kappa;
  const k=Math.round(sigma*Math.sqrt(N));
  const q=Math.floor(k*a/b), m=3n**BigInt(q);
  let good=0,rev=0,sa=0,sb=0,ab=0,a2=0,b2=0;
  for(let i=0;i<num;i++){
    let x;
    do{x=X+randomBits(bits+1);}while((BigInt(rnd())*x)>=(X<<32n));
    const P=((x<<40n)+randomBits(40))<<BigInt(k),Q=m<<40n;
    const y=P>=3n*X*Q?P/(3n*Q):P/Q;
    assert.ok(y>=X&&y<3n*X);
    const ha=first(x),hb=first(y),hc=first(5n*x);
    good+=Number(hb===ha+k);rev+=Number(hb>ha+k);
    const v=(ha-N)/Math.sqrt(N)/sigma,w=(hc-N-Math.log(5)/kappa)/Math.sqrt(N)/sigma;
    sa+=v;sb+=w;ab+=v*w;a2+=v*v;b2+=w*w;
  }
  const corr=(ab-sa*sb/num)/Math.sqrt((a2-sa*sa/num)*(b2-sb*sb/num));
  console.log({bits,num,k,ratio:rounded(k/Math.sqrt(N)/sigma),align:rounded(good/num),reverse:rounded(rev/num),corr5:rounded(corr)});
}
for(const bits of [64,256,1024,2048])sample(bits,1600);
sample(8192,2400);
sample(32768,800);

