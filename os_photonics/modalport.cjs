'use strict';

const fdfdmode=require('./fdfdmode.cjs');
const finite=Number.isFinite;
const pair=z=>Array.isArray(z) && z.length===2 && z.every(finite);
const power=([a,b])=>a*a+b*b;
const sub=([a,b],[c,d])=>[a-c,b-d];
const scale=([a,b],f)=>[a*f,b*f];
function rotate([a,b],phase) {
  const c=Math.cos(phase),s=Math.sin(phase);
  return [a*c-b*s,a*s+b*c];
}

module.exports=function modalport(input) {
  const {index_profile:g,spacing_nm:h,wavelength_nm,polarization,
    z_nm,dz_nm:d,reference_z_nm:ref=z_nm,planes,condition_limit=1e8}=input;
  if (![z_nm,d,ref,z_nm+d,condition_limit].every(finite) || !(d>0 && z_nm+d>z_nm) ||
      condition_limit<1 || !Array.isArray(planes) || planes.length!==2 ||
      !planes.every(v=>Array.isArray(v) && v.length===g?.length && v.every(pair)))
    throw new RangeError('need two adjacent complex primary-field planes, finite z and positive step');
  const modeset=fdfdmode(input);
  const te=polarization==='TE', k=2*Math.PI/wavelength_nm;
  const q=g.map(n=>te ? 1 : 1/(n*n));
  const scaleFlux=h*1e-9*(te ? 1/376.730313668 : 376.730313668)/(2*k*d);
  // Signed discrete current across the link, not a centered derivative
  // interpolated back to an individual cell.
  const flux=([a,b])=>scaleFlux*a.reduce((s,[x,y],i)=>s+q[i]*(x*b[i][1]-y*b[i][0]),0);
  const norm2=fields=>fields.reduce((s,row)=>s+row.reduce((v,z,i)=>v+q[i]*power(z),0),0);
  const residual=planes.map(row=>row.slice());
  let forward_W_m=0, backward_W_m=0;
  const modes=modeset.modes.map(mode=>{
    const {order,n_eff,beta_rad_m,residual_n2,window_delta_n_eff,mesh_delta_n_eff}=mode;
    const info={order,n_eff,beta_rad_m,residual_n2,window_delta_n_eff,mesh_delta_n_eff};
    // Exact dispersion of the three-point longitudinal second difference.
    const u=beta_rad_m*d*0.5e-9;
    if (!(u>0 && u<1)) return {...info,status:'unresolved_dispersion'};
    const ratio=Math.sqrt((1-u)*(1+u));
    const theta=2*Math.asin(u), sin=2*u*ratio, cos=1-2*u*u;
    const condition=(1+Math.abs(cos))/sin;
    const phase=theta*((ref-z_nm)/d);
    const detail={...info,phase_step_rad:theta,discrete_beta_rad_m:theta/d*1e9,
      flux_ratio:ratio,condition_number:finite(condition) ? condition : null};
    if (!finite(condition) || condition>condition_limit)
      return {...detail,status:'ill_conditioned'};
    if (!(Math.abs(phase)*Number.EPSILON<1e-6))
      return {...detail,status:'unresolved_reference'};
    // f is normalized to 1 W/m for continuous z. Project the primary
    // field using the transverse generalized eigenproblem's mass q.
    const f=mode.fields[te?'E_V_m':'H_A_m'].map(z=>z[0]);
    const mass=f.reduce((s,x,i)=>s+q[i]*x*x,0);
    const amplitude=planes.map((row,j)=>{
      const c=[0,0];
      row.forEach(([x,y],i)=>{
        c[0]+=q[i]*f[i]*x;
        c[1]+=q[i]*f[i]*y;
      });
      const value=scale(c,1/mass);
      row.forEach((_,i)=>{residual[j][i]=sub(residual[j][i],scale(value,f[i]));});
      return value;
    });
    const [x,y]=sub(amplitude[1],scale(amplitude[0],cos));
    const diff=[y/sin,-x/sin];
    const b=scale(sub(amplitude[0],diff),0.5);
    const a=sub(amplitude[0],b);
    const forward=scale(rotate(a,phase),Math.sqrt(ratio));
    const backward=scale(rotate(b,-phase),Math.sqrt(ratio));
    const plus=power(forward),minus=power(backward);
    forward_W_m+=plus;
    backward_W_m+=minus;
    return {...detail,status:'resolved',forward,backward,forward_W_m:plus,backward_W_m:minus,
      net_W_m:plus-minus};
  });
  const net_W_m=flux(planes), residual_net_W_m=flux(residual);
  const balance_error_W_m=net_W_m-(forward_W_m-backward_W_m)-residual_net_W_m;
  const total=norm2(planes);
  const residual_norm_fraction=total>0 ? norm2(residual)/total : null;
  if (![scaleFlux,net_W_m,residual_net_W_m,balance_error_W_m,forward_W_m,backward_W_m,
    total,residual_norm_fraction ?? 0].every(finite)) throw new RangeError('unresolved flux or projection');
  return {method:'adjacent-plane-discrete-flux',polarization,wavelength_nm,spacing_nm:h,
    z_nm,dz_nm:d,reference_z_nm:ref,condition_limit,
    primary_field:te?'Ey_V_m':'Hy_A_m',x_nm:modeset.x_nm,
    diagnostics:modeset.diagnostics,warnings:modeset.warnings,box_count:modeset.box_count,
    resolved_count:modes.filter(m=>m.status==='resolved').length,modes,
    net_W_m,forward_W_m,backward_W_m,residual_net_W_m,residual_norm_fraction,
    residual_planes:residual,balance_error_W_m};
};
