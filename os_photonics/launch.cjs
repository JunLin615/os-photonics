'use strict';

const modes = require('./modes.cjs');
const Z0 = 376.730313668;
const positive = x => Number.isFinite(x) && x>0;
const sinc = x => x===0 ? 1 : Math.sin(x)/x;
const array = (n,f) => Array.from({length:n},(_,i) => f(i));
const distance = (x,y) => Math.hypot(x[0]-y[0],x[1]-y[1]);

function beam(spec,wavelength_nm,te) {
  const {waist_nm:r,power_W_m:P,medium_n:n,angle_deg=0,
    phase_rad=0,offset_nm=0,direction='forward'} = spec;
  if (![r,P,n].every(positive) || ![angle_deg,phase_rad,offset_nm].every(Number.isFinite) ||
      Math.abs(angle_deg)>=90 || !['forward','backward'].includes(direction)) {
    throw new RangeError('invalid waist, power, beam medium, tilt, phase, offset or direction');
  }
  const angle = angle_deg*Math.PI/180;
  const Y = n/Z0*(te ? Math.cos(angle) : 1/Math.cos(angle));
  const k = 2*Math.PI*n/wavelength_nm;
  // Intensity falls to exp(-2) at one radius on the z=0 plane.
  const E = Math.sqrt(2*P/(Y*r*1e-9*Math.sqrt(Math.PI/2)));
  return {r,E,offset_nm,phase_rad,kx:k*Math.sin(angle),
    signed_Y:direction==='forward' ? Y : -Y,
    angular_spread_rad:2/(k*r*Math.cos(angle))};
}

// Independent infinite-plane calculation. Integrate the Gaussian angular
// spectrum against the analytic transform of the mode core and two tails.
function spectral(mode,beams,a,nc,ns,te,panels) {
  const {u,w,n_eff:n,order} = mode;
  const odd = order%2===1;
  const edge = odd ? Math.sin(u) : Math.cos(u);
  const core = 1+(odd ? -1 : 1)*sinc(2*u);
  const tail = edge*edge/w;
  const weight = index => te ? n/Z0 : Z0*n/(index*index);
  const scale = Math.sqrt(2/(a*1e-9*(core*weight(nc)+tail*weight(ns))));
  const ds = 14/panels;
  const result = [[0,0],[0,0]];
  for (const b of beams) {
    for (let j=0;j<panels;j++) {
      const s = (j+0.5)*ds-7;
      const p = a*(b.kx+2*s/b.r);
      const inside = sinc(u-p)+(odd ? -1 : 1)*sinc(u+p);
      const outside = 2*edge*(odd ? w*Math.sin(p)+p*Math.cos(p)
        : w*Math.cos(p)-p*Math.sin(p))/(w*w+p*p);
      const angle = b.phase_rad-2*s*b.offset_nm/b.r+(odd ? Math.PI/2 : 0);
      const factor = b.E*scale*a*1e-9/4*ds*Math.exp(-s*s)/Math.sqrt(Math.PI);
      for (const k of [0,1]) {
        const Y = k===0 ? b.signed_Y : -b.signed_Y;
        const value = factor*(te ? (weight(nc)+Y)*(inside+outside)
          : (1+Y*weight(nc))*inside+(1+Y*weight(ns))*outside);
        result[k][0] += value*Math.cos(angle);
        result[k][1] += value*Math.sin(angle);
      }
    }
  }
  return result;
}

module.exports = function launch(input) {
  const {wavelength_nm,n_core,n_clad,thickness_nm,polarization,beams,
    intervals=2048,spectral_panels=512} = input;
  if (!Array.isArray(beams) || ![1,2].includes(beams.length) ||
      !Number.isInteger(intervals) || intervals%2!==0 || intervals<8 || intervals>32768 ||
      !Number.isInteger(spectral_panels) || spectral_panels<8 || spectral_panels>16384) {
    throw new RangeError('require one or two beams, even intervals 8..32768 and spectral_panels 8..16384');
  }
  const te = polarization==='TE';
  const waves = beams.map(b => beam(b,wavelength_nm,te));
  const half = input.half_width_nm ?? Math.max(thickness_nm,...waves.map(b => Math.abs(b.offset_nm)+5*b.r));
  if (!positive(half)) throw new RangeError('invalid half_width_nm');
  const step = 2*half/intervals;
  const x_nm = array(intervals+1,i => (i-intervals/2)*step);
  const E_V_m = [], H_A_m = [];
  for (const x of x_nm) {
    const e = [0,0], h = [0,0];
    for (const b of waves) {
      const mag = b.E*Math.exp(-(((x-b.offset_nm)/b.r)**2));
      const phi = b.phase_rad+b.kx*x;
      const components = [mag*Math.cos(phi),mag*Math.sin(phi)];
      for (const k of [0,1]) {
        e[k] += components[k];
        h[k] += (te ? -1 : 1)*b.signed_Y*components[k];
      }
    }
    E_V_m.push(e);
    H_A_m.push(h);
  }
  const guide = modes({wavelength_nm,n_core,n_clad,thickness_nm,polarization,
    launch:{x_nm,E_V_m,H_A_m}});
  if (waves.some(b => Math.abs(b.kx*step)>=Math.PI)) {
    guide.warnings.push('Spatial carrier reaches Nyquist. Increase intervals.');
  }
  if (waves.some(b => b.angular_spread_rad>=0.3)) {
    guide.warnings.push('Broad angular spread. Check the central-ray admittance approximation.');
  }
  if (waves.some(b => half-Math.abs(b.offset_nm)<3*b.r)) {
    guide.warnings.push('Beam extends near or beyond a window edge. Increase half_width_nm.');
  }
  const projected = guide.modes.map(m => {
    const args = [m,waves,thickness_nm/2,n_core,n_clad,te];
    const coarse = spectral(...args,spectral_panels);
    const [forward,backward] = spectral(...args,2*spectral_panels);
    return {
      order:m.order,n_eff:m.n_eff,...m.overlap,
      spectral:{forward,backward,forward_delta:distance(forward,coarse[0]),
        backward_delta:distance(backward,coarse[1])},
      forward_disagreement:distance(forward,m.overlap.forward),
      backward_disagreement:distance(backward,m.overlap.backward)
    };
  });
  return {
    method:'gaussian-slab-power-wave-projection',polarization,wavelength_nm,
    half_width_nm:half,step_nm:step,spectral_panels_used:2*spectral_panels,
    net_W_m:guide.launch_W_m,net_delta_W_m:guide.launch_delta_W_m,
    unprojected_net_W_m:guide.unprojected_net_W_m,
    beam_checks:waves.map(b => ({angular_spread_rad:b.angular_spread_rad,
      samples_per_radius:b.r/step,phase_step_rad:b.kx*step,
      edge_clearance_radii:(half-Math.abs(b.offset_nm))/b.r})),
    modes:projected,warnings:guide.warnings
  };
};
