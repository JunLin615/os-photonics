'use strict';
const rectband=require('../os_photonics/rectband.cjs');
const rectphase=require('../os_photonics/rectphase.cjs');
function check(ok) { if (!ok) throw Error('unexpected spectral response'); }
function near(x,y,t=1e-8) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const input={wavelength_nm:1550,n_core:3.48,n_clad:1.44,core_nm:[500,220],
  length_nm:5000,incident_sqrt_W:[[1,0],[1,0]],bandwidth_THz:10,degree:8,intervals:4};
const r=rectband({...input,interface_check:true});

check(r.status==='tracked' && r.fine.visibility>0.95 && r.fine.visibility<0.98);
near(r.fine.plus_W+r.fine.minus_W,2);
near(r.fine.degree_of_polarization,r.fine.visibility);
check(Math.abs(r.basis.delta_plus_W)>1 && r.frequency.gamma_error<0.01);
const base={...input,degree:6};
const q=rectband(base);
check(q.basis.status==='missing_witness');
const replay=rectband({...base,delay_fs:q.compensation.delay_fs,phase_rad:q.compensation.phase_rad});
near(replay.fine.plus_W,q.compensation.peak_plus_W);
near(replay.fine.visibility,q.compensation.visibility);
check(replay.fine.visibility>q.fine.visibility);

// The square guide has no modal delay. An imposed delay has the exact
// rectangular-band Fourier transform, including its carrier phase.
const square={...base,core_nm:[400,400]};
const half=rectband({...square,delay_fs:50,phase_rad:0.41,incident_sqrt_W:[[2,0],[0,1]]});
const phase=0.41+2*Math.PI*half.center_THz*0.05;
near(half.fine.visibility,0.8*2/Math.PI);
near(half.fine.plus_W,2.5-4/Math.PI*Math.sin(phase));
near(half.fine.degree_of_polarization,Math.hypot(3,8/Math.PI)/5);
near(half.fine.stokes_W[3],8/Math.PI*Math.cos(phase));

// All five endpoint phasors coincide, yet each interval spans one cycle.
const nullFringe=rectband({...square,delay_fs:400});
near(nullFringe.fine.visibility,0);
near(nullFringe.fine.plus_W,1);
near(nullFringe.fine.max_step_rad,2*Math.PI);
near(nullFringe.compensation.delay_fs,0);

// Independent single-frequency limit at the same physical scales.
const narrow=rectband({...base,bandwidth_THz:0.0001});
const mono=rectphase(base);
near(narrow.fine.plus_W,mono.plus_W);
near(narrow.fine.minus_W,mono.minus_W);
near(narrow.compensation.delay_fs,mono.differential_delay_fs,0.002);
const missing=rectband({...base,n_core:1.44});
check(missing.status==='missing_witness' && missing.fine.visibility===undefined);
for (const bad of [{bandwidth_THz:-1},{intervals:5},{incident_sqrt_W:[[0,0],[0,0]]}]) {
  let failed=false;
  try {rectband({...base,...bad});} catch {failed=true;}
  check(failed);
}

// Independent compact support and two parity-resolved slab limits.
const audit=r.interface_check;
const mid=audit.points[2];
for (const pol of ['Ex','Ey']) {
  const q=mid[pol];
  check(q.fine.n_eff>q.coarse.n_eff && q.fine.negative_margin>1e-12);
  check(q.lower_n_eff>r.fine.samples[2][pol+'_n_eff']);
  check(q.lower_n_eff<q.upper_n_eff);
}
// Normal Ey in the thin enclosing slab is limited by TM0. Check
// its independent symmetric even-TM dispersion equation directly.
const u=mid.Ey.upper_n_eff;
const h=Math.sqrt(input.n_core**2-u*u),g=Math.sqrt(u*u-input.n_clad**2);
near(h*Math.tan(h*Math.PI*220/1550)/input.n_core**2,g/input.n_clad**2);
check(mid.phase_interval_rad[1]-mid.phase_interval_rad[0]>2*Math.PI);
near(audit.plus_interval_W[0],0);
near(audit.plus_interval_W[1],2);
check(Math.abs(audit.fine.plus_W-audit.coarse.plus_W)<0.05);

// Short distance constrains the fringe. Exchanging axes reverses
// signed phase and exchanges the slab bounds.
const short=rectband({...base,core_nm:[220,500],length_nm:100,interface_check:true}).interface_check;
const center=short.points[2];
near(center.phase_interval_rad[0],-0.02*mid.phase_interval_rad[1]);
near(center.phase_interval_rad[1],-0.02*mid.phase_interval_rad[0]);
check(short.plus_interval_W[0]>1.8 && short.plus_interval_W[1]<2);
check(short.fine.plus_W>short.plus_interval_W[0] && short.fine.plus_W<short.plus_interval_W[1]);
