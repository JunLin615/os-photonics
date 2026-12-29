'use strict';

const channel = require('./channel.cjs');
const grid = (nx,ny,f) => Array.from({length:ny},(_,j) =>
  Array.from({length:nx},(_,i) => f(i,j)));
const dot = (a,b) => a.reduce((v,x,i) => v+x*b[i],0);

// Old nodes sit at odd fine-grid indices. The external Dirichlet
// samples map to -1 and 2*N+1 on the fine grid.
function prolong(g,outside) {
  function get(i,j) { return g[j]?.[i] ?? outside; }
  return grid(2*g[0].length+1,2*g.length+1,(i,j) => {
    const a=Math.floor((i-1)/2), b=Math.floor(i/2);
    const c=Math.floor((j-1)/2), d=Math.floor(j/2);
    return (get(a,c)+get(b,c)+get(a,d)+get(b,d))/4;
  });
}

module.exports = function channelcheck(input) {
  const {index_grid:g,refined_grid,n_clad,spacing_nm:h,padding_cells:p=3,
    min_overlap=0.95,cutoff_margin_n2=1e-5,cluster_gap_n2=1e-6} = input;
  const nx=g?.[0]?.length, ny=g?.length;
  if (!Number.isInteger(p) || p<1 || ![nx,ny].every(n => n>=3 && n<=32 && n+2*p<=65) ||
      ![min_overlap,cutoff_margin_n2,cluster_gap_n2].every(x => Number.isFinite(x) && x>=0) ||
      min_overlap>1) throw new RangeError('require 3..32 samples, positive padding within 65 and valid warning thresholds');
  const base=channel(input);
  const padded=grid(nx+2*p,ny+2*p,(i,j) => g[j-p]?.[i-p] ?? n_clad);
  let fine=refined_grid;
  if (fine===undefined) {
    const eps=prolong(g.map(row => row.map(n => n*n)),n_clad*n_clad);
    fine=eps.map(row => row.map(e => e===n_clad*n_clad ? n_clad : Math.sqrt(e)));
  } else if (!Array.isArray(fine) || fine.length!==2*ny+1 ||
      !fine.every(row => Array.isArray(row) && row.length===2*nx+1) ||
      !g.every((row,j) => row.every((n,i) => fine[2*j+1][2*i+1]===n))) {
    throw new RangeError('refined_grid must have shape 2N+1 and preserve every original node');
  }
  const wider=channel({...input,index_grid:padded});
  const finer=channel({...input,index_grid:fine,spacing_nm:h/2});
  const warnings=[];
  function warn(run,code,order) { warnings.push({run,code,order}); }

  function summarize(run,s) {
    const {spacing_nm,diagnostics,iterations,max_transverse_phase_step_rad}=s;
    for (const d of diagnostics) {
      if (d.status!=='bound_candidate') warn(run,d.status,d.order);
      if (Math.abs(d.margin_n2)<=cutoff_margin_n2+d.residual_n2) warn(run,'near_cutoff',d.order);
      if (diagnostics.some(t => t!==d &&
          Math.abs(t.margin_n2-d.margin_n2)<=cluster_gap_n2+t.residual_n2+d.residual_n2))
        warn(run,'clustered_orders',d.order);
    }
    // Shared physical rectangle from the outermost coarse cell faces.
    function weight(i,n,m) {
      const d=Math.abs(2*i-(m-1))*spacing_nm;
      return d<n*h ? 1 : d===n*h ? 0.5 : 0;
    }
    const modes=s.modes.map(({field_m_inv,...mode}) => {
      let power=0,shared=0,fourth=0;
      field_m_inv.forEach((row,j) => row.forEach((v,i) => {
        const q=(v*spacing_nm*1e-9)**2;
        power+=q;
        shared+=q*weight(i,nx,s.nx)*weight(j,ny,s.ny);
        fourth+=q*v*v;
      }));
      return {...mode,power,shared_power:shared,effective_area_um2:1e12*power*power/fourth};
    });
    return {nx:s.nx,ny:s.ny,spacing_nm,wall_span_nm:[(s.nx+1)*spacing_nm,(s.ny+1)*spacing_nm],
      iterations,max_transverse_phase_step_rad,diagnostics,modes};
  }
  const baseline=summarize('baseline',base);
  const window=summarize('window',wider);
  const mesh=summarize('mesh',finer);

  function compare(run,s,report) {
    const h_m=s.spacing_nm*1e-9;
    const target=s.modes.map(m => m.field_m_inv.flat().map(x => x*h_m));
    const rows=base.modes.map(m => {
      const g0=m.field_m_inv;
      const mapped=run==='mesh' ? prolong(g0,0) :
        grid(s.nx,s.ny,(i,j) => g0[j-p]?.[i-p] ?? 0);
      const v=mapped.flat().map(x => x*h_m);
      const mapped_power=dot(v,v);
      const overlap_powers=target.map(t => dot(v,t)**2/(mapped_power*dot(t,t)));
      const best=overlap_powers.indexOf(Math.max(...overlap_powers));
      return {order:m.order,mapped_power,overlap_powers,best,
        projection_power:overlap_powers.reduce((a,b) => a+b,0)};
    });
    const matches=rows.map(({best,...row},i) => {
      const a=baseline.modes[i], b=report.modes[best];
      if (!b) {
        warn(run,'no_match',row.order);
        return {...row,best_order:null};
      }
      const overlap=row.overlap_powers[best];
      const delta=b.n_eff**2-a.n_eff**2;
      if (a.order!==b.order) warn(run,'order_exchange',a.order);
      if (rows.some((other,k) => k!==i && other.best===best)) warn(run,'shared_match',a.order);
      if (overlap<min_overlap) warn(run,'weak_overlap',a.order);
      if (Math.min(a.n_eff**2,b.n_eff**2)-n_clad**2<=Math.abs(delta)+a.residual_n2+b.residual_n2)
        warn(run,'cutoff_sensitive',a.order);
      return {...row,best_order:b.order,best_overlap:overlap,n_eff_delta:b.n_eff-a.n_eff,
        shared_power_delta:b.shared_power-a.shared_power,edge_fraction_delta:b.edge_fraction-a.edge_fraction,
        area_delta_um2:b.effective_area_um2-a.effective_area_um2};
    });
    for (const d of s.diagnostics) {
      const original=base.diagnostics[d.order];
      if (original.status!==d.status) warn(run,'status_change',d.order);
    }
    return {target_orders:report.modes.map(m => m.order),matches};
  }
  const window_comparison=compare('window',wider,window);
  const mesh_comparison=compare('mesh',finer,mesh);
  return {method:'channel-window-mesh',wavelength_nm:input.wavelength_nm,n_clad,
    refinement:refined_grid===undefined ? 'bilinear_permittivity' : 'supplied_nested',
    padding_cells:p,min_overlap,cutoff_margin_n2,cluster_gap_n2,
    baseline,window,mesh,window_comparison,mesh_comparison,warnings};
};
