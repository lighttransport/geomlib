#!/usr/bin/env node
// Generates the Lean grid tables for the global 1e-6 arccosine bound
// (`formal/mathlib/GlobalAcosBound.lean`): the arccos grid identity per node,
// the sqrt(Q) rational brackets, and the per-node error bound for every
// k = 1..63 with N = 64.  The emitted values are plain rational literals that
// Lean closes with norm_num/nlinarith; nothing here is trusted at proof time.
//
//   node gen_acos_bound_tables.mjs > tables.lean
//
// The output is split into three sections the proof concatenates:
//   (1) grid cores  : node_k  (|partial| <= 25/1e8) + sqrt_Q_lo/hi + pi bounds
//   (2) direct bridges (z = k/sqrtQ <= 1/2): |efn(k/64)| <= 25/1e8 + 2*tailD
//   (3) band bridges (z > 1/2) via the pi/4 shift and a rational interval
//       bracket on w = (k-s)/(k+s): |efn(k/64)| <= 25/1e8 + 2*T
'use strict';
const N = 64;
const D_DIRECT = 15, D_BAND = 20, D_W = 12, DD = 15n;
const M_DIRECT = 12;

// P coefficients c0..c6 (ascending).
const C = [[13176793n,8388608n],[-3600117n,16777216n],[11910123n,134217728n],
  [-13079357n,268435456n],[7180469n,268435456n],[-2956115n,268435456n],
  [9669553n,4294967296n]];

const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b];}return a||1n;};
const F=(n,d=1n)=>{if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return[n/g,d/g];};
const addF=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const subF=(a,b)=>F(a[0]*b[1]-b[0]*a[1],a[1]*b[1]);
const mulF=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
const divF=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const rAbs=a=>a[0]<0n?[-a[0],a[1]]:a;
const rPow=(a,e)=>{let r=[1n,1n];for(let i=0;i<e;i++)r=mulF(r,a);return r;};
const rCmp=(a,b)=>{const l=a[0]*b[1],rr=b[0]*a[1];return l<rr?-1:l>rr?1:0;};
const fl=f=>f[1]===1n?f[0].toString():`(${f[0]}:ℝ)/${f[1]}`;

function Pfrac(p,q){let an=0n,ad=1n,pwn=1n,pwd=1n;
  for(let i=0;i<C.length;i++){const[cn,cd]=C[i];an=an*(cd*pwd)+(cn*pwn)*ad;ad*=(cd*pwd);
    let gg=gcd(an,ad);an/=gg;ad/=gg;pwn*=p;pwd*=q;gg=gcd(pwn,pwd);pwn/=gg;pwd/=gg;}return[an,ad];}
function sqrtFloor(Q,Dp){const t=BigInt(Q)*(10n**BigInt(2*Dp));
  let x=BigInt(Math.floor(Math.sqrt(Q)*Math.pow(10,Dp)));
  while(x*x>t)x--;while((x+1n)*(x+1n)<=t)x++;return x;}
function rS(x,M){let s=[0n,1n];for(let n=0;n<M;n++){let pw=[1n,1n];
  for(let j=0;j<2*n+1;j++)pw=mulF(pw,x);
  s=addF(s,mulF(F((n%2===0)?1n:-1n,BigInt(2*n+1)),pw));}return s;}
const floorDiv=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
const ceilDiv=(a,b)=>a>=0n?(a+b-1n)/b:-((-a)/b);
const band=z=>z>0.5;

let out='';
out+='-- Grid tables for the global 1e-6 arccosine bound (N=64).\n';
out+='-- Generated; do not edit. See formal/scripts/gen_acos_bound_tables.mjs.\n\n';

// (1) sqrt / pi helper lemmas (dedup by Q) + grid cores
const qinfo=new Map();
for(let k=1;k<N;k++){const Q=2*N*N-k*k;const z=k/Math.sqrt(Q);
  const Dp = band(z)?D_BAND:D_DIRECT;
  if(!qinfo.has(Q)) qinfo.set(Q,{D:Dp,lo:sqrtFloor(Q,Dp)});
}
out+='set_option maxHeartbeats 16000000 in\n';
for(const [Q,{D,lo}] of qinfo){
  const sc=10n**BigInt(D); const t=BigInt(Q)*sc*sc; const perfect=(lo*lo===t);
  const lowV=perfect?lo-1n:lo;
  out+=`lemma sqrt_${Q}_lo : (${lowV}:ℝ)/${sc} < Real.sqrt ${Q} := by\n  rw [Real.lt_sqrt (by norm_num)]; norm_num\n`;
  out+=`lemma sqrt_${Q}_hi : Real.sqrt ${Q} < (${lo+1n}:ℝ)/${sc} := by\n  rw [Real.sqrt_lt (by norm_num) (by norm_num)]; norm_num\n\n`;
}
out+=`lemma pi_lo_bound : (31415926535897932384:ℝ)/10000000000000000000 < Real.pi := by\n  nlinarith [Real.pi_gt_d20]\n`;
out+=`lemma pi_hi_bound : Real.pi < (31415926535897932385:ℝ)/10000000000000000000 := by\n  nlinarith [Real.pi_lt_d20]\n\n`;
for(let k=1;k<N;k++){
  const Q=2*N*N-k*k, z=k/Math.sqrt(Q);
  const [pn,pd]=Pfrac(BigInt(N*N-k*k),BigInt(N*N));
  const A=F(BigInt(k)*pn,BigInt(N)*pd);
  const {D,lo}=qinfo.get(Q); const sc=10n**BigInt(D);
  const loS=`(${lo}:ℝ)/${sc}`, hiS=`(${lo+1n}:ℝ)/${sc}`;
  if(!band(z)){
    const M=M_DIRECT;let rn=0n,rd=1n,num=BigInt(k),den=1n;
    for(let n=0;n<M;n++){const tn=(n%2===0?1n:-1n)*num,td=BigInt(2*n+1)*den;rn=rn*td+tn*rd;rd=rd*td;
      let gg=gcd(rn,rd);rn/=gg;rd/=gg;num*=BigInt(k*k);den*=BigInt(Q);gg=gcd(num,den);num/=gg;den/=gg;}
    out+=`lemma node_${k} : |${fl(A)} - 2*((${fl(F(rn,rd))})/Real.sqrt ${Q})| ≤ 25/100000000 := by\n`;
    out+=`  set s := Real.sqrt ${Q}\n  have hs_lo : ${loS} < s := sqrt_${Q}_lo\n  have hs_hi : s < ${hiS} := sqrt_${Q}_hi\n`;
    out+=`  have hs_pos : (0:ℝ) < s := Real.sqrt_pos.mpr (by norm_num)\n`;
    out+=`  have he : ${fl(A)} - 2*((${fl(F(rn,rd))})/s) = (${fl(A)}*s - 2*(${fl(F(rn,rd))}))/s := by field_simp\n`;
    out+=`  rw [he, abs_div, abs_of_pos hs_pos, div_le_iff₀ hs_pos, abs_le]\n  constructor <;> nlinarith [hs_lo, hs_hi]\n\n`;
  }
}

// (2) direct bridges
for(let k=1;k<N;k++){
  const Q=2*N*N-k*k, z=k/Math.sqrt(Q); if(band(z))continue;
  const [pn,pd]=Pfrac(BigInt(N*N-k*k),BigInt(N*N)); const A=F(BigInt(k)*pn,BigInt(N)*pd);
  let rn=0n,rd=1n,num=BigInt(k),den=1n;
  for(let n=0;n<M_DIRECT;n++){const tn=(n%2===0?1n:-1n)*num,td=BigInt(2*n+1)*den;rn=rn*td+tn*rd;rd=rd*td;
    let gg=gcd(rn,rd);rn/=gg;rd/=gg;num*=BigInt(k*k);den*=BigInt(Q);gg=gcd(num,den);num/=gg;den/=gg;}
  const R=F(rn,rd);
  out+=`lemma efn_node_${k} : |efn (${k}/${N} : ℝ)| ≤ 25/100000000 + 2*((1/2)*(1/4)^${M_DIRECT}*(1-1/4)⁻¹) := by\n`;
  out+=`  have hQ : (0:ℝ) < ${Q} := by norm_num\n`;
  out+=`  have hA : mfn (${k}/${N} : ℝ) = ${fl(A)} := by\n    unfold mfn; rw [div_pow, ← Ppoly_eval]; unfold Ppoly; simp only [eval_add, eval_mul, eval_pow, eval_C, eval_X]; unfold c0 c1 c2 c3 c4 c5 c6; norm_num\n`;
  out+=`  have harc : rfn (${k}/${N} : ℝ) = 2*Real.arctan ((${k}:ℝ)/Real.sqrt ${Q}) := by\n    unfold rfn; have := arccos_grid ${k} ${N} (by norm_num) (by norm_num); convert this using 2 <;> norm_num\n`;
  out+=`  unfold efn; rw [hA, harc]\n`;
  out+=`  have hS : (∑ n ∈ Finset.range ${M_DIRECT}, GeomLib.ArctanEnclosure.term ((${k}:ℝ)/Real.sqrt ${Q}) n) = ${fl(R)}/Real.sqrt ${Q} := by\n    rw [sumfact_gen ${k} ${Q} hQ ${M_DIRECT}]; norm_num\n`;
  out+=`  have hnode : |${fl(A)} - 2*(${fl(R)}/Real.sqrt ${Q})| ≤ 25/100000000 := by\n    have := node_${k}; convert this using 2 <;> ring\n`;
  out+=`  have htail : |Real.arctan ((${k}:ℝ)/Real.sqrt ${Q}) - ${fl(R)}/Real.sqrt ${Q}| ≤ (1/2)*(1/4)^${M_DIRECT}*(1-1/4)⁻¹ := by\n    rw [← hS]; apply arctan_tail_bound; rw [abs_of_nonneg (by positivity)]; have hsp : (0:ℝ) < Real.sqrt ${Q} := Real.sqrt_pos.mpr hQ; rw [div_le_iff₀ hsp]; nlinarith [Real.sq_sqrt hQ.le]\n`;
  out+=`  exact direct_bridge hnode htail\n\n`;
}

// (3) band bridges (interval on w)
for(let k=1;k<N;k++){
  const Q=2*N*N-k*k, z=k/Math.sqrt(Q); if(!band(z))continue;
  const sc=10n**BigInt(D_W); const lo=sqrtFloor(Q,D_W);
  const L=[lo,sc],H=[lo+1n,sc],kF=F(BigInt(k));
  const wlo=divF(subF(kF,H),addF(kF,H));
  const whi=divF(subF(kF,L),addF(kF,L));
  const awlo=rAbs(wlo),awhi=rAbs(whi),wmax=rCmp(awlo,awhi)>=0?awlo:awhi;
  const wf=Number(wmax[0])/Number(wmax[1]);
  let M=3; while(Math.pow(wf,2*M+1)*9/8 > 8e-8) M++;
  const Slo=rS(wlo,M),Shi=rS(whi,M);
  const Traw=mulF(rPow(wmax,2*M+1),F(9n,8n));
  const p=10n**DD;
  const SloR=F(floorDiv(Slo[0]*p,Slo[1]),p),ShiR=F(ceilDiv(Shi[0]*p,Shi[1]),p);
  const Tl=addF(Traw,subF(Slo,SloR)),Thi=addF(Traw,subF(ShiR,Shi));
  const [pn,pd]=Pfrac(BigInt(N*N-k*k),BigInt(N*N));const A=F(BigInt(k)*pn,BigInt(N)*pd);
  const sumL=`(∑ n ∈ Finset.range ${M}, GeomLib.ArctanEnclosure.term (${fl(wlo)}) n)`;
  const sumH=`(∑ n ∈ Finset.range ${M}, GeomLib.ArctanEnclosure.term (${fl(whi)}) n)`;
  const tailblk=(w,S,SR,Tl2,sum)=>`    have h1 := arctan_tail_abs (w := (${fl(w)} : ℝ)) (by norm_num) ${M}
    have hgap : |${sum} - (${fl(SR)} : ℝ)| ≤ ${fl(subF(Tl2,Traw))} := by
      simp only [Finset.sum_range_succ, Finset.sum_range_zero, GeomLib.ArctanEnclosure.term]; norm_num
    have htri : |Real.arctan (${fl(w)} : ℝ) - (${fl(SR)} : ℝ)| ≤ |Real.arctan (${fl(w)} : ℝ) - ${sum}| + |${sum} - (${fl(SR)} : ℝ)| := by
      rw [show Real.arctan (${fl(w)} : ℝ) - (${fl(SR)} : ℝ) = (Real.arctan (${fl(w)} : ℝ) - ${sum}) + (${sum} - (${fl(SR)} : ℝ)) by ring]
      exact abs_add_le _ _
    have htail : |Real.arctan (${fl(w)} : ℝ) - ${sum}| ≤ ${fl(Traw)} := by
      have hle : |(${fl(w)} : ℝ)|^(2*${M}+1) * (1-(${fl(w)}:ℝ)^2)⁻¹ ≤ ${fl(Traw)} := by
        have hwle : |(${fl(w)} : ℝ)| ≤ (${fl(rAbs(w))}) := by rw [abs_of_neg (by norm_num)]; norm_num
        have hp := pow_le_pow_left₀ (abs_nonneg _) hwle (2*${M}+1)
        have hinv : (1-(${fl(w)}:ℝ)^2)⁻¹ ≤ 9/8 := by
          rw [inv_le_comm₀ (by nlinarith [sq_abs (${fl(w)}:ℝ), hwle, abs_nonneg (${fl(w)}:ℝ)]) (by norm_num)]
          nlinarith [sq_abs (${fl(w)}:ℝ), hwle, abs_nonneg (${fl(w)}:ℝ)]
        exact le_trans (mul_le_mul hp hinv (by positivity) (by positivity)) (by norm_num)
      exact le_trans h1 hle
    linarith [htri, htail, hgap]`;
  out+=`lemma efn_node_${k} : |efn (${k}/${N} : ℝ)| ≤ 25/100000000 + 2*(${fl(Traw)}) := by\n`;
  out+=`  have hQ : (0:ℝ) < ${Q} := by norm_num\n  have hs : (Real.sqrt ${Q})^2 = ${Q} := Real.sq_sqrt hQ.le\n  have hsp : (0:ℝ) < Real.sqrt ${Q} := Real.sqrt_pos.mpr hQ\n`;
  out+=`  have hA : mfn (${k}/${N} : ℝ) = ${fl(A)} := by\n    unfold mfn; rw [div_pow, ← Ppoly_eval]; unfold Ppoly; simp only [eval_add, eval_mul, eval_pow, eval_C, eval_X]; unfold c0 c1 c2 c3 c4 c5 c6; norm_num\n`;
  out+=`  have harc : rfn (${k}/${N} : ℝ) = 2*Real.arctan ((${k}:ℝ)/Real.sqrt ${Q}) := by\n    unfold rfn; have := arccos_grid ${k} ${N} (by norm_num) (by norm_num); convert this using 2 <;> norm_num\n`;
  out+=`  unfold efn; rw [hA, harc]\n  set w := (${k}-Real.sqrt ${Q})/(${k}+Real.sqrt ${Q}) with hwdef\n`;
  out+=`  have hshift : Real.arctan ((${k}:ℝ)/Real.sqrt ${Q}) = Real.pi/4 + Real.arctan w := by\n    have hz1 : (${k}:ℝ)/Real.sqrt ${Q} ≤ 1 := by rw [div_le_one hsp]; nlinarith [hs, hsp]\n    have hz0 : (0:ℝ) ≤ (${k}:ℝ)/Real.sqrt ${Q} := by positivity\n    rw [show Real.arctan ((${k}:ℝ)/Real.sqrt ${Q}) = Real.pi/4 + Real.arctan (((${k}:ℝ)/Real.sqrt ${Q}-1)/(1+(${k}:ℝ)/Real.sqrt ${Q})) from arctan_pi4_shift hz0 hz1]\n    congr 1; rw [hwdef]; field_simp; ring\n`;
  out+=`  rw [hshift]\n`;
  out+=`  have hwlo : (${fl(wlo)} : ℝ) < w := by\n    rw [hwdef]; rw [lt_div_iff₀ (by positivity : (0:ℝ) < ${k}+Real.sqrt ${Q})]; nlinarith [hs, hsp]\n`;
  out+=`  have hwhi : w < (${fl(whi)} : ℝ) := by\n    rw [hwdef]; rw [div_lt_iff₀ (by positivity : (0:ℝ) < ${k}+Real.sqrt ${Q})]; nlinarith [hs, hsp]\n`;
  out+=`  have hSlo : |Real.arctan (${fl(wlo)} : ℝ) - (${fl(SloR)} : ℝ)| ≤ ${fl(Tl)} := by\n`+tailblk(wlo,Slo,SloR,Tl,sumL)+`\n`;
  out+=`  have hShi : |Real.arctan (${fl(whi)} : ℝ) - (${fl(ShiR)} : ℝ)| ≤ ${fl(Thi)} := by\n`+tailblk(whi,Shi,ShiR,Thi,sumH)+`\n`;
  out+=`  have har_lo : (${fl(SloR)} : ℝ) - ${fl(Tl)} < Real.arctan w := by\n    have h2 : Real.arctan (${fl(wlo)} : ℝ) < Real.arctan w := by rwa [Real.arctan_lt_arctan_iff]\n    linarith [abs_le.mp hSlo]\n`;
  out+=`  have har_hi : Real.arctan w < (${fl(ShiR)} : ℝ) + ${fl(Thi)} := by\n    have h2 : Real.arctan w < Real.arctan (${fl(whi)} : ℝ) := by rwa [Real.arctan_lt_arctan_iff]\n    linarith [abs_le.mp hShi]\n`;
  out+=`  have hpl := pi_lo_bound\n  have hph := pi_hi_bound\n`;
  out+=`  rw [show (${fl(A)}:ℝ) - 2*(Real.pi/4 + Real.arctan w) = (${fl(A)}) - Real.pi/2 - 2*Real.arctan w by ring]\n`;
  out+=`  rw [abs_le]; constructor <;> nlinarith [har_lo, har_hi, hpl, hph]\n\n`;
}
process.stdout.write(out);
