'use strict';

const tau = 2*Math.PI;
const positive = x => Number.isFinite(x) && x>0;
const pair = a => Array.isArray(a) && a.length===2 &&
  Number.isFinite(a[0]) && Number.isFinite(a[1]);
function sinc(x) {
  return x===0 ? 1 : Math.sin(Math.PI*x)/(Math.PI*x);
}
function rotate([a,b], phase) {
  const c = Math.cos(phase), s = Math.sin(phase);
  return [a*c-b*s, a*s+b*c];
}

function opening(aperture) {
  if (aperture === undefined) return () => true;
  const {shape,width_nm,height_nm,diameter_nm} = aperture;
  if (shape==='circle' && positive(diameter_nm))
    return (x,y) => Math.hypot(x,y)<=diameter_nm/2;
  if (shape==='rectangle' && positive(width_nm) && positive(height_nm))
    return (x,y) => Math.abs(x)<=width_nm/2 && Math.abs(y)<=height_nm/2;
  throw Error('expected circle with diameter_nm or rectangle with width_nm and height_nm');
}

module.exports = function farfield({wavelength_nm,n=1,dx_nm:dx,dy_nm:dy,field,
                                    directions,aperture,focal_length_nm:f}) {
  if (![wavelength_nm,n,dx,dy].every(positive) ||
      (f!==undefined && (!Number.isFinite(f) || f===0)))
    throw Error('positive wavelength, index and pitches and nonzero focal length required');
  const h = field?.length, w = field?.[0]?.length;
  if (!Array.isArray(field) || !h || !w || !Array.isArray(directions) || !directions.length)
    throw Error('expected nonempty field and directions');
  const lambda = wavelength_nm/n, area = dx*dy;
  if (![lambda,area].every(positive)) throw Error('unresolved scales');
  const inside = opening(aperture);
  const pixels = [];
  let l1=0, input=0, output=0, edge=0, lensStep=0, radius=0, open=0;
  const pupil = field.map((row,j) => {
    if (!Array.isArray(row) || row.length!==w) throw Error('expected rectangular field');
    return row.map((value,i) => {
      if (!pair(value)) throw Error('expected finite complex pairs');
      const x=(i-(w-1)/2)*dx, y=(j-(h-1)/2)*dy;
      const magnitude = Math.hypot(...value);
      input += magnitude**2;
      if (!inside(x,y)) return [0,0];
      open++;
      if (!magnitude) return [0,0];
      const r = Math.hypot(x,y);
      radius = Math.max(radius,r);
      const phase = f===undefined ? 0 : -Math.PI*r*r/(lambda*f);
      if (f!==undefined) {
        const shift = Math.max((Math.abs(x)+dx/2)*dx,(Math.abs(y)+dy/2)*dy);
        lensStep = Math.max(lensStep,tau*shift/(lambda*Math.abs(f)));
      }
      const z = rotate(value,phase);
      pixels.push({x,y,z});
      output += magnitude**2;
      l1 += magnitude;
      if (!i || i===w-1 || !j || j===h-1) edge += magnitude**2;
      return z;
    });
  });

  const samples = directions.map(direction => {
    if (!pair(direction)) throw Error('expected [u,v] direction cosines');
    const [u,v] = direction;
    const transverse = Math.hypot(u,v);
    if (transverse>1) throw Error('direction outside propagating disk');
    const fx=u/lambda, fy=v/lambda;
    let real=0, imag=0;
    for (const {x,y,z} of pixels) {
      const [a,b] = rotate(z,-tau*(fx*x+fy*y));
      real += a;
      imag += b;
    }
    // Integrate each piecewise-constant rectangular pixel exactly.
    const envelope = sinc(dx*fx)*sinc(dy*fy);
    const amplitude_nm2 = [real*envelope*area,imag*envelope*area];
    const relative_intensity = l1 ? (Math.hypot(real,imag)/l1*envelope)**2 : null;
    if (!pair(amplitude_nm2) || (l1 && !Number.isFinite(relative_intensity)))
      throw Error('unresolved diffraction integral');
    return {u,v,theta_deg:Math.asin(transverse)*360/tau,
      phi_deg:transverse ? Math.atan2(v,u)*360/tau : null,
      amplitude_nm2,relative_intensity,
      beyond_nyquist:Math.abs(dx*fx)>0.5 || Math.abs(dy*fy)>0.5};
  });
  const diagnostics = {
    open_area_nm2:open*area, pupil_l1_nm2:l1*area,
    transmitted_fraction:input ? output/input : null,
    edge_fraction:output ? edge/output : null,
    lens_phase_step_bound_rad:lensStep, lens_undersampled:lensStep>Math.PI,
    max_center_radius_over_f:f===undefined ? null : radius/Math.abs(f)
  };
  if (![input,output,...Object.values(diagnostics).filter(x=>typeof x==='number')].every(Number.isFinite))
    throw Error('unresolved pupil scales');
  return {pupil,samples,diagnostics};
};
