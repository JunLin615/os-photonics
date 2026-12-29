'use strict';
const rectscan=require('../os_photonics/rectscan.cjs');
function check(ok) { if (!ok) throw Error('unexpected balanced receiver response'); }
function near(a,b,t=1e-8) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const grid=x=>Array.from({length:3},()=>Array(12).fill([x*1e-6,0]));
const input={wavelength_nm:1000,box_nm:[750,400],n_exterior:1,polarization:'Ey',
  instrument:{length_nm:180,guide:{core_nm:[360,180],n_core:2.25,n_clad:1.35}},
  guide:{core_nm:[450,200],n_core:1.8,n_clad:1.2},
  receive:{na:0.9,uncertainty:{phase_rad:0.05,rotation_rad:0.1},ex:grid(0),ey:grid(1)}};
const scan={...input,bandwidth_THz:8,lead_nm:12000,plane_shift_nm:3500,
  reference_sqrt_W:[1.5e-6,0],delays_fs:[0,75,200]};
const r=rectscan({...scan,lead_check:true,lead_index_tolerance:0.005});

for (const q of r.scan) {
  near((q.plus_W+q.minus_W)*1e12,(q.signal_W+q.reference_W)*1e12);
  near((q.plus_W-q.minus_W)*1e12,q.balanced_W*1e12);
  check(q.visibility<=1 && q.signal_W>q.direct.signal_W);
}
check(r.scan[1].visibility>0.999 && r.scan[2].visibility<0.02);
check(Math.abs(r.scan[1].basis.balanced_delta_W)>1e-12);
check(r.nodes.every(q=>q.reference_error<1e-10 && q.reciprocity_error<1e-10));

// Independent midpoint integration in physical detector coordinates.
for (const q of r.scan) {
  const M=512;
  let diff=0;
  for (let j=0;j<r.intervals;j++) {
    const u=r.nodes[j],v=r.nodes[j+1];
    for (let i=0;i<M;i++) {
      const t=(i+0.5)/M,lerp=(x,y)=>x+(y-x)*t;
      const [x,y]=u.full.amplitude.map((z,l)=>lerp(z,v.full.amplitude[l]));
      const p=lerp(u.full.lead_rad,v.full.lead_rad);
      const h=2*Math.PI*q.delay_fs*lerp(u.frequency_THz,v.frequency_THz)*1e-3;
      const a=x*Math.cos(p)-y*Math.sin(p),b=x*Math.sin(p)+y*Math.cos(p);
      const c=1.5e-6*Math.cos(h),d=1.5e-6*Math.sin(h);
      diff+=((a+c)**2+(b+d)**2-(a-c)**2-(b-d)**2)/2;
    }
  }
  near(diff*1e12/M/r.intervals,q.balanced_W*1e12,1e-6);
}

// Matched uniform guides have known TE10 beta. Moving the declared
// port plane cannot move the detector or change the measured fringe.
const guide={...input.guide,n_core:1.2};
const plain={...scan,guide,instrument:{guide,length_nm:0},tail:6,harmonics:2,
  lead_nm:25000,plane_shift_nm:0,lead_check:true};
const left=rectscan(plain),right=rectscan({...plain,plane_shift_nm:25000});
left.nodes.forEach((u,i)=>{
  const beta=2*Math.PI/u.wavelength_nm*Math.sqrt(1.2**2-(u.wavelength_nm/1500)**2);
  near(u.full.lead_rad,beta*25000);
  u.detector_sqrt_W.forEach((a,j)=>near(a*1e6,right.nodes[i].shifted_sqrt_W[j]*1e6));
});
left.scan.forEach((q,i)=>near(q.balanced_W*1e12,right.scan[i].balanced_W*1e12));

// One cycle per interval aliases to a constant at every endpoint.
// A narrow band isolates the flat-envelope analytic sinc limit.
const narrow=rectscan({...plain,lead_nm:0,bandwidth_THz:0.001,delays_fs:[0,500000,4000000]});
near(narrow.scan[1].visibility/narrow.scan[0].visibility,2/Math.PI,1e-6);
check(narrow.scan[2].visibility<1e-6);
for (const bad of [{intervals:3},{plane_shift_nm:13000},{reference_sqrt_W:[0,0]}]) {
  let failed=false;
  try {rectscan({...scan,...bad});} catch {failed=true;}
  check(failed);
}

// Holding either junction order fixed, the sign follows the lead
// phase. This is a crossed experiment, not two independent errors.
const row=r.scan[1],q=row.lead_check;
check(q.sampled_sign==='undetermined' && q.conditional_sign==='undetermined');
check(q.lower_W<0 && row.balanced_W>0 && q.lower_junction_W>0 && q.lower_lead_W<0);
near((q.propagation_delta_W+q.junction_delta_W)*1e12,row.basis.balanced_delta_W*1e12);
check(q.refined.every(v=>v.balanced_W<0 && v.lower_junction_W<0));
check(Math.abs(q.refined[2].balanced_W-q.refined[1].balanced_W)<5e-14);
const matched=rectscan({...scan,lead_check:true,lead_index_tolerance:0.005,
  reference_lead_nm:scan.lead_nm});
const comp=matched.scan[1].lead_check;
check(comp.sampled_sign==='positive' && comp.conditional_sign==='positive');
near(comp.propagation_delta_W,0,1e-25);
near(comp.conditional_radius_W,0,1e-25);
near(matched.lead_midpoint_error_rad,0);
check(matched.nodes.every((v,i)=>v.detector_sqrt_W[0]===r.nodes[i].detector_sqrt_W[0]));
// Every retained homogeneous lead basis contains the exact TE10.
for (const u of left.nodes) for (const k of [6,8,10]) {
  const exact=Math.sqrt(1.2**2-(u.wavelength_nm/1500)**2);
  near(u['order'+k].n_eff,exact);
}
for (const q of left.scan) near(q.lead_check.propagation_delta_W*1e12,0);
