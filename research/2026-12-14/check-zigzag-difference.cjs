'use strict';
// Exact interval verification of the binary difference entropy and exponents.
const assert=require('node:assert/strict');
const S=10n**24n;
const dn=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),up=(a,b)=>-dn(-a,b);
const rat=(n,d=1)=>[dn(BigInt(n)*S,BigInt(d)),up(BigInt(n)*S,BigInt(d))];
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a];
const sub=(x,y)=>add(x,neg(y));
function mul([a,b],[c,d]){
  const p=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);
  return [dn(p[0],S),up(p[3],S)];
}
function div(x,[a,b]){
  assert(a>0n);return mul(x,[dn(S*S,b),up(S*S,a)]);
}
const abs=([a,b])=>[0n,b>-a?b:-a];
const lt=([a,b],[c,d])=>assert(b<c);
const one=rat(1),two=rat(2),three=rat(3);
function ln(x){
  const z=div(sub(x,one),add(x,one)),y=mul(z,z);
  lt(abs(z),rat(8,10));
  let sum=rat(0),t=z;
  for(let i=1;i<321;i+=2){sum=add(sum,div(t,rat(i))); t=mul(t,y);}
  assert(6n*8n**321n*S<10n**321n);
  return add(mul(two,sum),[-1n,1n]);
}
const l2=ln(two),l3=ln(three),lg=x=>div(ln(x),l2),m=x=>Number(x[0]+x[1])/2e24;
const lambda=div(l3,l2),beta=sub(lambda,one),g=sub(mul(two,beta),one);
lt(rat(58496,100000),beta); lt(beta,rat(58497,100000));
const alpha=div(one,lambda),delta=sub(one,alpha);
lt(neg(add(mul(alpha,lg(alpha)),mul(delta,lg(delta)))),rat(96,100));
// Return times to [0,g) for h -> h-beta mod 1. For a disjoint
// translate, the fractional part of t*beta lies between g and 1-g.
for (const [t,n] of [[1,0],[2,1],[3,1],[4,2],[6,3]]) {
  const r=sub(mul(rat(t),beta),rat(n));
  if(t!==2)lt(g,r); // equality at t=2 by g=2*beta-1
  lt(r,sub(one,g));
}
for(const r of [sub(three,mul(rat(5),beta)),sub(mul(rat(7),beta),rat(4))]){
  lt(rat(0),r);lt(r,g);
}
lt(add(rat(31971,100000),rat(135,10000)),div(one,three));
const loss=div(mul(rat(1,100),rat(1,100)),rat(8*34,100));
function edge(a,b,i){
  const x=rat(a,1000),y=rat(b,1000);
  const u=i%2?sub(one,x):x,v=i%2?sub(one,y):y;
  const t=sub(u,v),p=div(t,u),v0=sub(one,u);
  const z=div(mul(v,t),add(mul(u,u),mul(v0,v0)));
  const c=sub(one,mul(two,z)),a0=lg(div(c,p)),b0=lg(div(sub(one,p),p)),d=lg(div(c,z));
  const e=add(b0,d),sgn=rat(i%2?-2:2);
  const f=add(neg(lg(c)),mul(two,sub(add(mul(a0,mul(u,v0)),mul(e,mul(u,v))),add(mul(b0,v),mul(d,mul(v,v))))));
  const left=mul(sgn,add(mul(a0,sub(one,mul(two,u))),mul(e,v)));
  const right=mul(sgn,sub(sub(mul(e,u),b0),mul(two,mul(d,v))));
  return {left,right,a0,d,off:div(abs(e),two),f};
}
const chains=[[500,224,690,310,776,500],[500,223,684,292,708,316,777,500]];
const tables=chains.map(x=>x.slice(0,-1).map((a,i)=>edge(a,x[i+1],i)));
for(const a of tables)for(const b of tables)for(let i=0;i<b.length;i++){
  const prev=i?b[i-1]:a.at(-1),next=b[i];
  const grad=add(prev.right,next.left);
  lt(abs(grad),rat(1,100));
  const diag=add(prev.d,next.a0),w=index=>index===0?rat(3,2):one;
  const penalty=div(add(mul(prev.off,w(i-1)),mul(next.off,w((i+1)%b.length))),w(i));
  lt(rat(34,100),sub(diag,penalty));
}
const [f5,f7]=tables.map(a=>a.reduce((s,x)=>add(s,x.f),rat(0)));
const n5=div(sub(mul(rat(7),g),one),two),n7=div(sub(one,mul(rat(5),g)),two);
const total=add(add(mul(n5,f5),mul(n7,f7)),loss);
lt(total,rat(1187,1000));
const B=rat(42549,100000),D=div(rat(1187,1000),lambda);
const bound=div(mul(three,D),add(rat(5),div(D,B)));
lt(bound,rat(33236,100000));
const j=sub(lg(rat(53,30)),beta),s=sub(beta,j);
const D53=add(mul(rat(5,3),j),mul(rat(3,2),div(s,lambda)));
const B53=mul(rat(9,20),D53);
lt(B53,rat(32564,100000));lt(div(one,rat(9)),j);
console.log({f5:m(f5),f7:m(f7),total:m(total),D:m(D),rate:m(bound),rate53:m(B53)});
// Bounds in the parallelogram argument.
lt(total,rat(11861,10000));
const Dnew=div(rat(11861,10000),lambda),Hnew=div(mul(B,Dnew),add(B,Dnew));
lt(Hnew,rat(27126,100000));
const j4=sub(one,beta),s4=sub(beta,j4);
const B4=add(j4,div(s4,lambda)),D4=add(mul(rat(5,3),j4),mul(rat(3,2),div(s4,lambda)));
lt(B4,rat(523,1000));lt(mul(rat(3,5),B4),rat(31971,100000));lt(mul(rat(3,8),D4),rat(31971,100000));
for(const [b0,h0] of [[B,rat(27126,100000)],[rat(523,1000),rat(31971,100000)]]){
  lt(div(b0,mul(three,h0)),rat(56,100));
  lt(sub(div(one,three),h0),rat(1,10));
}
const j572=sub(lg(rat(143,75)),beta);
lt(div(one,three),j572);
const D572=add(mul(rat(5,3),j572),mul(rat(3,2),div(sub(beta,j572),lambda)));
function productExponent(D,d){
  const t=div(rat(4),add(one,d));
  return div(sub(mul(D,add(div(one,d),t)),one),add(one,add(div(two,d),t)));
}
const r572=productExponent(D572,rat(2,3)),rbinary=productExponent(Dnew,sub(div(Dnew,B),one));
lt(r572,rat(33301,100000));lt(rbinary,rat(28565,100000));
console.log({B4:m(B4),D4:m(D4),Hnew:m(Hnew),r572:m(r572),rbinary:m(rbinary)});
for(const [hnum,rho,dens] of [[31971,1127,582],[27126,1686,210]]){
  const h=rat(hnum,100000);
  const blank=div(sub(one,mul(two,h)),h);
  const upper=div(mul(two,sub(mul(rat(4),h),one)),mul(three,h));
  lt(rat(rho,1000),blank);lt(upper,rat(dens,1000));
  console.log({H:m(h),gap:m(blank),density:m(upper)});
}
