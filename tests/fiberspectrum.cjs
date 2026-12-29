'use strict';
const fiberspectrum=require('../os_photonics/fiberspectrum.cjs');
const fiberhe=require('../os_photonics/fiberhe.cjs');
const fiberhigher=require('../os_photonics/fiberhigher.cjs');
const check=ok=>{if (!ok) throw Error('unexpected spectral result');};
const near=(x,y,t)=>{if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y);};
const p={wavelength_nm:1550,radius_nm:500,n_core:1.8,n_clad:1,source:'synthetic',
  forward:{HE11_x:[1,0],TM01:[1,0]},lengths_nm:[0,1e6,1e7,2.6e7],sigma_THz:0.1,
  sector:{radius_nm:500,center_rad:0,span_rad:Math.PI}};
const r=fiberspectrum(p),[zero,mm,cm,alias]=r.samples;
check(mm.status==='computed'&&zero.status==='computed');
near(zero.pairs[0].coherence_abs,1,1e-12);
near(zero.sector_net_W,zero.monochromatic_W,1e-6);
near(r.forward_W,2,1e-12);

// Independent differential delay using energy velocity in frozen
// dielectrics. For TM01 the magnetic Sturm-Liouville equation gives
// ng = <n^2>_axial_flux / neff. HE11 uses the full six-field energy.
const he=fiberhe(p),tm=fiberhigher(p).modes[1];
const ngTM=(1+(1.8**2-1)*tm.core_power_fraction)/tm.n_eff;
const delay=1e6*(he.diagnostics.frozen_energy_group_index-ngTM)/299792.458;
const visibility=Math.exp(-0.5*(2*Math.PI*delay*p.sigma_THz)**2);
near(mm.pairs[0].delay_ps,delay,1e-7);
near(mm.pairs[0].coherence_abs,visibility,3e-6);
const base=(he.core_power_fraction+tm.core_power_fraction)/2;
near(mm.sector_net_W,base+(mm.monochromatic_W-base)*visibility,1e-4);
check(cm.status==='unresolved'&&cm.sector_net_W===null&&cm.pairs[0].coherence===null);
// Close to a full turn per bin: comparing wrapped phasors alone fails.
check(alias.pairs[0].max_step_rad>2*Math.PI&&alias.issues.includes('beat_phase_step'));
check(alias.sector_net_W===null&&alias.pairs[0].coherence_delta<1e-5);
check(Math.abs(alias.spectral_delta_W)<r.forward_W*r.tolerance);

// Scaling both indices with wavelength fixes V and beta at every
// frequency. Full-core flux is invariant even for a very long guide.
function material(n) {
  return {source:'synthetic linear scaling',samples:[1500,1600].map(w=>[w,n*w/1550,0])};
}
const flat=fiberspectrum({...p,n_core:material(1.8),n_clad:material(1),
  forward:{HE11_x:[1,0],HE11_y:[0,1],TM01:[1,0]},
  lengths_nm:[0,2.6e7],sector:{...p.sector,span_rad:2*Math.PI},intervals:24,panels:4});
for (const x of flat.samples) {
  check(x.status==='computed');
  near(x.sector_net_W,2*he.core_power_fraction+tm.core_power_fraction,1e-7);
  for (const pair of x.pairs) near(pair.coherence_abs,1,1e-10);
}
for (const bad of [{radius_nm:396.38},{sigma_THz:0},{intervals:31},{port:{}},
    {n_core:{source:'knot',samples:[[1500,1.8,0],[1550,1.8,0],[1600,1.8,0]]}},
    {n_core:material(1.8),sigma_THz:2},{n_core:[1.8,0.01]}]) {
  let failed=false;
  try {fiberspectrum({...p,...bad});} catch {failed=true;}
  check(failed);
}
