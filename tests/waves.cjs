'use strict';
const waves = require('../os_photonics/waves.cjs');
const tau = 2 * Math.PI;
const base = {wavelength_nm: 600, dx_nm: 200, dy_nm: 200, z_nm: 150};
const plane = (h, w, kx, ky, amp = 1, shift = 0) =>
  Array.from({length: h}, (_, y) => Array.from({length: w}, (_, x) => {
    const phase = tau * (kx * x / w + ky * y / h) + shift;
    return [amp * Math.cos(phase), amp * Math.sin(phase)];
  }));

function near(a, b) {
  if (Array.isArray(b)) {
    if (a.length !== b.length) throw Error('shape mismatch');
    b.forEach((v, i) => near(a[i], v));
  } else if (!(Math.abs(a - b) < 1e-11)) {
    throw Error('expected ' + b + ', got ' + a);
  }
}

function rejects(args, reason) {
  try {
    waves({...base, ...args});
  } catch (e) {
    if (e.message.includes(reason)) return;
    throw e;
  }
  throw Error('invalid input accepted');
}

const normal = waves({...base, field: plane(3, 4, 0, 0), n: 2});
near(normal.field, plane(3, 4, 0, 0, -1));
near(normal.diagnostics.normalized_forward_flux, 1);

// Non-square, negative y frequency, oblique TM. ky/k = -3/5, kz/k = 4/5.
const oblique = waves({...base, ex: plane(5, 3, 0, 0, 0), ey: plane(5, 3, 0, -1)});
near(oblique.ey, plane(5, 3, 0, -1, 1, 0.2 * tau));
near(oblique.ez, plane(5, 3, 0, -1, 0.75, 0.2 * tau));
near(oblique.diagnostics.normalized_forward_flux, 1.25);

// Negative Nyquist kx/k = -1.5. Evanescent Ez is in quadrature.
const decay = Math.exp(-Math.PI * Math.sqrt(5) / 4);
const ev = waves({...base, ex: plane(1, 4, -2, 0), ey: plane(1, 4, 0, 0, 0)});
near(ev.ex, plane(1, 4, -2, 0, decay));
near(ev.ez, plane(1, 4, -2, 0, decay * 3 / Math.sqrt(5), -tau / 4));
near(ev.diagnostics.normalized_forward_flux, 0);
near(ev.diagnostics.nyquist_fraction, 1);
near(ev.diagnostics.evanescent_fraction, 1);
near(ev.diagnostics.output_transverse_mean_square, decay ** 2);

// A discrete slit has equal spectrum amplitudes. Its three bins have
// kz/k = 0,1,0 so only the DC term acquires a quarter-cycle phase.
const slit = [[[1, 0], [0, 0], [0, 0]]];
near(waves({...base, field: slit}).field,
     [[[2/3, 1/3], [-1/3, 1/3], [-1/3, 1/3]]]);
near(waves({...base, field: slit, z_nm: 0}).field, slit);
rejects({ex: plane(1, 3, 1, 0), ey: plane(1, 3, 0, 0, 0)}, 'grazing');
rejects({field: slit, z_nm: -1}, 'nonnegative');
rejects({field: [[[NaN, 0]]]}, 'finite');
rejects({field: slit, ex: slit}, 'ambiguous');
rejects({ex: slit, ey: [[[0, 0]]]}, 'width');


// Independent nonseparable DFT for small arbitrary complex inputs.
function direct(field, dx, dy, z, wavelength) {
  const h = field.length, w = field[0].length;
  const grid = fn => Array.from({length: h}, (_, j) =>
    Array.from({length: w}, (_, i) => fn(i, j)));
  function dft(values, sign) {
    return grid((u, v) => {
      let a = 0, b = 0;
      for (let j = 0; j < h; j++) for (let i = 0; i < w; i++) {
        const [x, y] = values[j][i];
        const phase = sign * tau * (u*i/w + v*j/h);
        a += x*Math.cos(phase) - y*Math.sin(phase);
        b += x*Math.sin(phase) + y*Math.cos(phase);
      }
      return [a,b];
    });
  }
  const bins = dft(field, -1);
  return dft(grid((i,j) => {
    const fx = (i >= w/2 ? i-w : i)/(w*dx);
    const fy = (j >= h/2 ? j-h : j)/(h*dy);
    const q = wavelength**-2 - fx**2 - fy**2;
    const phase = q>0 ? tau*z*Math.sqrt(q) : 0;
    const gain = (q<0 ? Math.exp(-tau*z*Math.sqrt(-q)) : 1)/(w*h);
    const [x,y] = bins[j][i];
    return [gain*(x*Math.cos(phase)-y*Math.sin(phase)),
            gain*(x*Math.sin(phase)+y*Math.cos(phase))];
  }), 1);
}

for (const [h,w] of [[8,16],[7,8],[4,5],[3,7],[1,8],[8,1]]) {
  const field = Array.from({length:h},(_,j)=>Array.from({length:w},(_,i)=>
    [Math.cos(i*j+0.37*j),Math.sin(i+1.33*j)]));
  const snapshot = JSON.stringify(field);
  const propagated = waves({field,dx_nm:203,dy_nm:241,z_nm:313,wavelength_nm:532});
  near(propagated.field,direct(field,203,241,313,532));
  if (JSON.stringify(field)!==snapshot) throw Error('modified input');
}

// kx/k = 3/5 for an oblique TM wave in the xz plane.
const tm = waves({...base,dx_nm:125,ex:plane(4,8,1,0),ey:plane(4,8,0,0,0)});
near(tm.ex,plane(4,8,1,0,1,0.2*tau));
near(tm.ez,plane(4,8,1,0,-0.75,0.2*tau));
near(tm.diagnostics.normalized_forward_flux,1.25);

// Complex Poynting vector. Opposite reactive signs for TM and TE,
// neither carries real power through the full plane.
const Z0=376.730313, alpha=Math.sqrt(1.5**2-1);
const vector_flux={field_unit_v_m:2};
const go=(ex,ey)=>waves({...base,ex,ey,vector_flux}).vector_flux;
const waveX=plane(1,4,-2,0), blank=plane(1,4,0,0,0);
const tmFlux=go(waveX,blank), teFlux=go(blank,waveX);
near(tmFlux.h_a_m[0][0][1],[0,-2*decay/(Z0*alpha)]);
near(teFlux.complex_flux_w_m2[0][0][2],[0,-2*alpha*decay**2/Z0]);
near(tmFlux.complex_flux_w_m2[0][0][2],[0,2*decay**2/(Z0*alpha)]);
near(tmFlux.forward_w,0);

const interfere=(w,dx,ey,center,size)=>waves({...base,z_nm:0,dx_nm:dx,
  ex:plane(1,w,0,0,0),ey:[ey],vector_flux:{field_unit_v_m:1,
    rectangle_nm:{center:[center,0],size:[size,200]}}}).vector_flux;
const pair=plane(1,5,1,0)[0].map(([r,i])=>[r-.8,i]);
const back=interfere(5,150,pair,0,60);
const sinc=x=>Math.sin(x)/x;
near(back.rectangle_flux_w[0]*2*Z0/(60*200e-18),1.24-1.28*sinc(Math.PI*60/750));
near(back.cell_flux_w[0]*2*Z0/(750*200e-18),1.24);
near(back.closure_w/back.forward_w,0);
const shifted=interfere(5,150,pair,750/4,60);
near(shifted.rectangle_flux_w[1]*2*Z0/(60*200e-18),-.32*sinc(Math.PI*60/750));

// Orders +1 and -2 beat three times per period, not once. One exact
// fringe in the window eliminates the cross term, even off center.
const mixed=plane(1,4,1,0)[0].map((z,i)=>[z[0]+(-1)**i,z[1]]);
const win=interfere(4,400,mixed,132,1600/3);
near(win.rectangle_flux_w[0]/win.forward_w,1/3);
near(win.rectangle_flux_w[1]/win.forward_w,0);
rejects({field:waveX,vector_flux},'requires ex and ey');
rejects({ex:waveX,ey:blank,vector_flux:{field_unit_v_m:0}},'field_unit_v_m');

// Oblique TM along -y in glass. Both H and flux scale with host index.
const glass=waves({...base,n:1.5,dy_nm:200/1.5,z_nm:0,
  ex:plane(5,2,0,0,0),ey:plane(5,2,0,-1),vector_flux:{field_unit_v_m:2,
    rectangle_nm:{center:[17,-30],size:[110,230]}}}).vector_flux;
near(glass.h_a_m[0][0][0],[-3/(.8*Z0),0]);
near(glass.rectangle_flux_w[0]*Z0/(110*230e-18),3/.8);
near(glass.complex_flux_w_m2[0][0][1],[-3*.75/(.8*Z0),0]);

// For the forward pair the bottom has backflow and BOTH z walls
// have positive outward flux. Lateral inflow balances them.
const region={center:[0,0],size:[60,200]};
const closed=waves({...base,z_nm:0,dx_nm:150,ex:plane(1,5,0,0,0),ey:[pair],
  vector_flux:{field_unit_v_m:1,rectangle_nm:region,box_depth_nm:300}}).vector_flux.box;
const faces=closed.outward_w;
near(faces.zmin[0]/back.rectangle_flux_w[0],-1);
near(faces.zmax[0]*2*Z0/(60*200e-18),1.24-1.28*Math.cos(.4*Math.PI)*sinc(Math.PI*60/750));
near((faces.xmin[0]+faces.xmax[0])/(faces.zmin[0]+faces.zmax[0]),-1);
near(closed.closure_w.map(v=>v/closed.reactive_w),[0,0]);

// TE evanescent plane. Integrated electric energy follows the exponential
// intensity law. The magnetic/electric ratio is u²+alpha².
const slab=waves({...base,ex:blank,ey:waveX,
  vector_flux:{...vector_flux,rectangle_nm:region,box_depth_nm:150}}).vector_flux.box;
const Ue=60*200*150e-27*decay**2*(1-decay**2)/(Z0*299792458*Math.PI*alpha);
near(slab.electric_j/Ue,1);
near(slab.magnetic_j/Ue,1.5**2+alpha**2);
near(slab.outward_w.zmax[1]/slab.outward_w.zmin[1],-(decay**2));
near(slab.net_w[1]/slab.reactive_w,1);
near(slab.net_w[0]/slab.reactive_w,0);

// Lossless forward wave. Equal time-averaged electric and magnetic
// energies in glass. Total equals power times transit time.
const normalBox=waves({...base,n:1.5,ex:[[[1,0]]],ey:[[[0,0]]],
  vector_flux:{...vector_flux,rectangle_nm:region,box_depth_nm:80}}).vector_flux.box;
near(normalBox.electric_j/normalBox.magnetic_j,1);
near((normalBox.electric_j+normalBox.magnetic_j)/normalBox.outward_w.zmax[0]*
  299792458/(1.5*80e-9),1);
rejects({ex:blank,ey:waveX,vector_flux:{...vector_flux,box_depth_nm:1}},'box requires');

// Transparent oscillator with omega/omega0=1/2. The independent
// oscillator kinetic + potential energy multiplies vacuum electric
// energy by B(1+r²)/(1-r²)², while phase epsilon uses B/(1-r²).
const host={model:'sellmeier',source:'synthetic transparent oscillator',
  valid_nm:[500,700],terms:[[.75,90000]]};
const boxOptions={...vector_flux,rectangle_nm:region,box_depth_nm:300};
const hostCase={...base,z_nm:0,n:host,ex:[[[1,0]]],ey:[[[0,0]]],vector_flux:boxOptions};
const inHost=waves(hostCase), box=inHost.vector_flux.box;
const omegaRatio=.5, phaseEps=1+.75/(1-omegaRatio**2);
const storedEps=1+.75*(1+omegaRatio**2)/(1-omegaRatio**2)**2;
near(box.stored.electric_j/box.electric_j,storedEps/phaseEps);
near(box.stored.total_j/box.outward_w.zmax[0]*299792458/300e-9,
  (storedEps+phaseEps)/(2*Math.sqrt(phaseEps)));
near(inHost.diagnostics.host.group_index,7/(3*Math.sqrt(2)));
near(box.reactive_w/box.outward_w.zmax[0],0);

// A purely evanescent TE wave has stored energy but no real axial
// power. Its imaginary balance is unchanged at fixed phase index.
const evCase={...hostCase,dx_nm:200/Math.sqrt(2),ex:blank,ey:waveX};
const storedEv=waves(evCase).vector_flux.box;
const fixedEv=waves({...evCase,n:Math.sqrt(2)}).vector_flux.box;
near(storedEv.reactive_w/fixedEv.reactive_w,1);
near(storedEv.net_w[1]/storedEv.reactive_w,1);
near(storedEv.outward_w.zmin[0]/storedEv.reactive_w,0);
near(storedEv.stored.correction_j/fixedEv.electric_j,1/3);
rejects({...hostCase,n:{...host,terms:[[-.1,90000]]}},'nonnegative Sellmeier');
rejects({...hostCase,n:{...host,valid_nm:[700,900]}},'valid wavelength range');
rejects({...hostCase,n:{...host,terms:[[1,550**2]]}},'poles outside');

// Shift every populated bin by (+1,-1), away from the envelope Nyquist
// edges. Compare against direct, fully sampled electric plane waves.
{
  const combine = (k,l) => {
    const p=plane(5,5,k,l), q=plane(5,5,k-1,l+1,.4,.7);
    return p.map((row,j)=>row.map((z,i)=>z.map((x,t)=>x+q[j][i][t])));
  };
  const args = {...base,vector_flux:{field_unit_v_m:1e6,
    rectangle_nm:{size:[500,800],center:[250,100]},box_depth_nm:140,
    detector:{shape:[2,2],pitch_nm:[300,250],center_nm:[350,360]}}};
  const plain = waves({...args,ex:combine(1,-1),ey:plane(5,5,1,0,1,.6)});
  const shifted = waves({...args,ex:combine(0,0),ey:plane(5,5,0,1,1,.6),carrier_uv:[.6,-.6]});
  const a=plain.vector_flux,b=shifted.vector_flux;
  near(a.cell_flux_w,b.cell_flux_w);
  near(a.rectangle_flux_w,b.rectangle_flux_w);
  near(a.detector.pixel_W,b.detector.pixel_W);
  near(Object.values(a.box.outward_w),Object.values(b.box.outward_w));
  near(plain.diagnostics.normalized_forward_flux,shifted.diagnostics.normalized_forward_flux);
  if (!shifted.diagnostics.undersampled_propagating_disk) throw Error('missing shifted sampling warning');
  rejects({field:plane(1,1,0,0),carrier_uv:[1,0]},'carrier_uv');
}
