'use strict';

const channel = require('./channel.cjs');
const pair = x => Array.isArray(x) && x.length===2 && x.every(Number.isFinite);
const power = v => v.reduce((s,[a,b]) => s+a*a+b*b,0);

function advance(v,modes,dz_nm) {
  return v.map(([a,b],i) => {
    const phase = modes[i].beta_rad_m*dz_nm*1e-9;
    if (!(Math.abs(phase)*Number.EPSILON < 1)) throw new RangeError('unresolved phase');
    return [a*Math.cos(phase)-b*Math.sin(phase),a*Math.sin(phase)+b*Math.cos(phase)];
  });
}

function overlap(a,b,h) {
  let sum = 0;
  for (let j=0;j<a.length;j++) {
    for (let i=0;i<a[j].length;i++) sum += a[j][i]*b[j][i];
  }
  return sum*h*h;
}

function midpoint(a,b) {
  // Linear interpolation of relative permittivity on the shared grid.
  return {
    z_nm:a.z_nm+(b.z_nm-a.z_nm)/2,
    index_grid:a.index_grid.map((row,j) =>
      row.map((n,i) => Math.sqrt((n*n+b.index_grid[j][i]**2)/2)))
  };
}

module.exports = function taper(input) {
  const {wavelength_nm,n_clad,spacing_nm,incident,slices,count=incident?.length,
    refine=false,reflections=false,tolerance_n2,max_iterations} = input;
  if (reflections !== false) throw new RangeError('only forward scalar propagation is supported');
  if (!Array.isArray(incident) || incident.length!==count || !incident.every(pair) ||
      !(power(incident)>0) || !Number.isFinite(power(incident))) {
    throw new RangeError('supply a nonzero complex incident vector with count entries');
  }
  const nx = slices?.[0]?.index_grid?.[0]?.length, ny = slices?.[0]?.index_grid?.length;
  if (typeof refine!=='boolean' || !Array.isArray(slices) || slices.length<2 ||
      !slices.every((s,i) => Number.isFinite(s?.z_nm) && (!i || slices[i-1].z_nm<s.z_nm) &&
        Array.isArray(s.index_grid) && s.index_grid.length===ny &&
        s.index_grid.every(row => Array.isArray(row) && row.length===nx))) {
    throw new RangeError('need increasing z_nm and matching transverse grids');
  }

  const cache = new Map();
  function basis({index_grid,z_nm}) {
    const key = JSON.stringify(index_grid);
    if (!cache.has(key)) {
      const guide = channel({index_grid,wavelength_nm,n_clad,spacing_nm,count,tolerance_n2,max_iterations});
      cache.set(key,guide);
    }
    const {modes,diagnostics,iterations,max_transverse_phase_step_rad} = cache.get(key);
    const resolved = modes.length>0 && diagnostics.every(d =>
      d.status==='bound_candidate' || d.status==='below_cladding');
    return {modes,resolved,report:{z_nm,iterations,diagnostics,max_transverse_phase_step_rad,
      modes:modes.map(({order,n_eff,beta_rad_m,edge_fraction}) => ({order,n_eff,beta_rad_m,edge_fraction}))}};
  }

  function propagate(nodes) {
    const planes = nodes.map(basis);
    const result = {planes:planes.map(p => p.report)};
    if (!planes.every(p => p.resolved)) {
      return {...result,status:'missing_or_unresolved_basis',retained_fraction:null};
    }
    const first = planes[0].modes;
    if (incident.some(([a,b],i) => (a || b) && !first.some(m => m.order===i))) {
      throw new RangeError('incident amplitude assigned to an unavailable mode');
    }
    const inputPower = power(incident);
    let amplitudes = first.map(m => incident[m.order]);
    const segments = [];
    for (let j=1;j<planes.length;j++) {
      const left = planes[j-1].modes, right = planes[j].modes;
      const dz = nodes[j].z_nm-nodes[j-1].z_nm;
      if (!(dz>0 && Number.isFinite(dz))) throw new RangeError('unresolved longitudinal spacing');
      const matrix = right.map(b => left.map(a =>
        overlap(b.field_m_inv,a.field_m_inv,spacing_nm*1e-9)));
      // Differentiate input channels by modal order, never by a presumed
      // continuation through a crossing. Signed overlaps preserve gauge.
      const before = advance(amplitudes,left,dz/2);
      const after = matrix.map(row => [0,1].map(k =>
        row.reduce((sum,c,i) => sum+c*before[i][k],0)));
      amplitudes = advance(after,right,dz/2);
      const retained_fraction = power(amplitudes)/inputPower;
      const discarded_fraction = (power(before)-power(after))/inputPower;
      if (![retained_fraction,discarded_fraction].every(Number.isFinite)) {
        throw new RangeError('unresolved power');
      }
      segments.push({
        dz_nm:dz, overlap:matrix, outgoing:amplitudes, retained_fraction, discarded_fraction,
        omitted_by_input:left.map((_,i) => 1-matrix.reduce((s,row) => s+row[i]**2,0)),
        max_relative_phase_rad:Math.max(...[left,right].map(m =>
          (m[0].beta_rad_m-m.at(-1).beta_rad_m)*dz*1e-9))
      });
    }
    const retained_fraction = segments.at(-1).retained_fraction;
    return {...result,status:'solved',segments,outgoing:amplitudes,retained_fraction,
      discarded_fraction:segments.reduce((s,x) => s+x.discarded_fraction,0),
      outgoing_orders:planes.at(-1).modes.map(m => m.order)};
  }

  const result = {method:'forward-scalar-slice-overlap',reflections:false,
    wavelength_nm,n_clad,spacing_nm,count,...propagate(slices)};
  if (refine) {
    const fine = slices.flatMap((a,i) => i ? [midpoint(slices[i-1],a),a] : [a]);
    const refined = propagate(fine);
    result.refined = refined;
    if (result.status==='solved' && refined.status==='solved') {
      const difference = result.outgoing.map((v,i) =>
        v.map((x,k) => x-refined.outgoing[i][k]));
      result.longitudinal_delta = {
        retained_fraction:Math.abs(result.retained_fraction-refined.retained_fraction),
        relative_field_norm:Math.sqrt(power(difference)/power(incident))
      };
    }
  }
  return result;
};
