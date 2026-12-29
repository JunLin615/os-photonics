'use strict';

const channel = require('./channel.cjs');
const positive = x => Number.isFinite(x) && x > 0;

function material(spec) {
  if (positive(spec)) return () => spec;
  const rows = spec?.samples;
  if (typeof spec?.source !== 'string' || !spec.source.trim() ||
      !Array.isArray(rows) || rows.length < 2 ||
      !rows.every((r,i) => Array.isArray(r) && positive(r[0]) && positive(r[1]) &&
        (r.length===2 || (r.length===3 && r[2]===0)) && (!i || r[0]>rows[i-1][0]))) {
    throw new RangeError('expected positive real index or sourced increasing [nm,n,0] table');
  }
  return w => {
    const j = rows.findIndex(row => row[0]>=w);
    if (j < 0 || w < rows[0][0]) return null;
    const [x,n] = rows[j];
    if (w === x) return n;
    const [a,b] = rows[j-1];
    return b + (n-b)*(w-a)/(x-a);
  };
}

function validate(mask,limit) {
  const nx = mask?.[0]?.length, ny = mask?.length;
  if (!Array.isArray(mask) || !(nx>=5 && ny>=3 && nx<=limit && ny<=limit) ||
      !mask.every((row,j) => Array.isArray(row) && row.length===nx &&
        row.every((v,i) => (v===0 || v===1) && v===row[nx-1-i] &&
          (!v || (i>0 && i<nx-1 && j>0 && j<ny-1 && Math.abs(i-(nx-1)/2)>0.5))))) {
    throw new RangeError('require x-mirrored binary core_mask with cladding rim and central gap within grid limits');
  }
  const pending = new Set();
  mask.forEach((row,j) => row.forEach((v,i) => {
    if (v && i < nx/2) pending.add(j*nx+i);
  }));
  if (!pending.size) throw new RangeError('empty cores');
  const stack = [pending.values().next().value];
  while (stack.length) {
    const k = stack.pop();
    if (pending.delete(k)) stack.push(k-1,k+1,k-nx,k+nx);
  }
  if (pending.size) throw new RangeError('each core must be connected');
}

function symmetry(even,odd,h) {
  let e2 = 0, o2 = 0, left = 0;
  even.forEach((row,j) => row.forEach((v,i) => {
    const k = row.length-1-i;
    e2 += (v-row[k])**2;
    o2 += (odd[j][i]+odd[j][k])**2;
    if (i<k) left += v*odd[j][i];
  }));
  // Split the central column equally between the two half planes.
  return {
    even_error:h*Math.sqrt(e2), odd_error:h*Math.sqrt(o2),
    localization:0.5+Math.abs(left)*h*h
  };
}

function solve(mask,spacing_nm,n_core,n_clad,wavelength_nm,options) {
  const {length_nm:L,parity_tolerance=1e-4,tolerance_n2,max_iterations} = options;
  const index_grid = mask.map(row => row.map(x => x ? n_core : n_clad));
  const guide = channel({index_grid,spacing_nm,n_clad,wavelength_nm,count:2,
    tolerance_n2,max_iterations});
  const {diagnostics,modes,iterations,max_transverse_phase_step_rad} = guide;
  const info = {spacing_nm,diagnostics,iterations,max_transverse_phase_step_rad};
  if (modes.length < 2) {
    return {...info, status:diagnostics.some(d => d.status==='unconverged' ||
      d.status==='unresolved_cutoff') ? 'unresolved_pair' : 'missing_bound_pair'};
  }
  const [even,odd] = modes;
  const parity = symmetry(even.field_m_inv,odd.field_m_inv,spacing_nm*1e-9);
  const dn = even.n_eff-odd.n_eff;
  const uncertainty = even.residual_n2/(2*even.n_eff) + odd.residual_n2/(2*odd.n_eff);
  Object.assign(info,parity,{even_n:even.n_eff,odd_n:odd.n_eff,
    edge_fraction:Math.max(even.edge_fraction,odd.edge_fraction),
    splitting_n:dn,residual_scale_n:uncertainty});
  if (!(dn > Math.max(uncertainty,32*Number.EPSILON*n_core))) {
    return {...info,status:'unresolved_splitting'};
  }
  if (Math.max(parity.even_error,parity.odd_error)>parity_tolerance) {
    return {...info,status:'parity_mismatch'};
  }

  // Positive-z phases in the normalized (even ± odd)/sqrt(2) basis.
  const halfBeat = Math.PI*L*dn/wavelength_nm;
  const carrier = Math.PI*L*(even.n_eff+odd.n_eff)/wavelength_nm;
  if (!Number.isFinite(carrier) || Math.abs(carrier)*Number.EPSILON >= 1) {
    return {...info,status:'unresolved_phase'};
  }
  const c = Math.cos(carrier), s = Math.sin(carrier);
  const a = Math.cos(halfBeat), b = Math.sin(halfBeat);
  const through_power = a*a, cross_power = b*b;
  return {
    ...info,status:'solved',beat_length_nm:wavelength_nm/dn,coupling_length_nm:wavelength_nm/(2*dn),
    differential_phase_rad:2*halfBeat,phase_residual_scale_rad:2*Math.PI*L*uncertainty/wavelength_nm,
    through:[c*a,s*a],cross:[-s*b,c*b],through_power,cross_power,
    through_over_cross_dB:Math.min(Math.abs(a),Math.abs(b)) < 1e-14
      ? null : 20*Math.log10(Math.abs(a/b))
  };
}

module.exports = function coupler(input) {
  const {wavelengths_nm,length_nm,spacing_nm,core_mask,refine=false,parity_tolerance=1e-4} = input;
  if (!Array.isArray(wavelengths_nm) || !wavelengths_nm.length || !wavelengths_nm.every(positive) ||
      !Number.isFinite(length_nm) || length_nm<0 || !positive(spacing_nm) ||
      !positive(parity_tolerance) || parity_tolerance>=1 || typeof refine!=='boolean') {
    throw new RangeError('invalid wavelength, length, spacing, parity tolerance or refinement flag');
  }
  validate(core_mask,refine ? 32 : 65);
  const fine = refine && core_mask.flatMap(row => {
    const expanded = row.flatMap(v => [v,v]);
    return [expanded,expanded];
  });
  const coreAt = material(input.n_core), cladAt = material(input.n_clad);
  const samples = wavelengths_nm.map(wavelength_nm => {
    const n_core = coreAt(wavelength_nm), n_clad = cladAt(wavelength_nm);
    const point = {wavelength_nm,n_core,n_clad};
    if (!n_core || !n_clad) return {...point,status:'outside_material_domain'};
    if (n_core<=n_clad) return {...point,status:'no_index_guidance'};
    if ((n_core-n_clad)*(n_core+n_clad)/(2*n_core*n_core)>0.05) {
      return {...point,status:'unsupported_contrast'};
    }
    const result = {...point,...solve(core_mask,spacing_nm,n_core,n_clad,wavelength_nm,input)};
    if (refine) {
      const refined = solve(fine,spacing_nm/2,n_core,n_clad,wavelength_nm,input);
      result.refined = refined;
      if (result.status==='solved' && refined.status==='solved') {
        result.mesh_delta = {
          coupling_length_nm:Math.abs(result.coupling_length_nm-refined.coupling_length_nm),
          differential_phase_rad:Math.abs(result.differential_phase_rad-refined.differential_phase_rad),
          cross_power:Math.abs(result.cross_power-refined.cross_power)
        };
      }
    }
    return result;
  });
  return {method:'scalar-even-odd-beating', length_nm, parity_tolerance,
    solved_count:samples.filter(p => p.status==='solved').length,samples};
};
