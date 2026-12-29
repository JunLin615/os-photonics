'use strict';
const fiberhe=require('./fiberhe.cjs');
const fiberhigher=require('./fiberhigher.cjs');
const focus=require('./focus.cjs');
const tau=2*Math.PI;
const positive=x=>Number.isFinite(x)&&x>0;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite);
const sq=([x,y])=>x*x+y*y;
const zero=()=>[0,0];
const sum=(v,z,a)=>{v[0]+=a*z[0];v[1]+=a*z[1];};
const power=v=>v.reduce((a,z)=>a+sq(z),0);

function projection(count=2) {
  const forward=Array.from({length:count},zero),backward=Array.from({length:count},zero);
  function add(E,H,e,h,j,area) {
    for (let i=0;i<2;i++) {
      const k=1-i,s=(1-2*i)*area/4;
      sum(forward[j],E[i],s*h[k]);sum(forward[j],H[k],s*e[i]);
      sum(backward[j],E[i],s*h[k]);sum(backward[j],H[k],-s*e[i]);
    }
  }
  function result() {
    if (![...forward,...backward].every(pair) || !Number.isFinite(power(forward)+power(backward)))
      throw new RangeError('nonfinite projection');
    return {forward,backward,forward_W:power(forward),backward_W:power(backward)};
  }
  return {add,result};
}

// K0 through K3, followed by the exact integrals of x K_l(x)^2
// from x to infinity. Bound the range to avoid tail underflow.
function tails(x) {
  if (!(x>0 && x<=300)) throw new RangeError('disk requires 0 < w R/a <= 300');
  const step=Math.acosh(1+50/x)/192;
  let a=0,b=0;
  for (let i=0;i<192;i++) {
    const c=Math.cosh(step*(i+0.5)),v=step*Math.exp(-x*c);
    a+=v;b+=v*c;
  }
  const c=a+2*b/x,d=b+4*c/x;
  return {K:[a,b,c],I:[b*b-a*a,a*c-b*b,b*d-c*c].map(v=>v*x*x/2)};
}

const Z0=376.730313668;
function tailWeight(mode,a,R,n_clad) {
  const {w}=mode,base=tails(w),edge=tails(w*R/a);
  let flux=0,norm=0;
  if (mode.harmonics_at_radius) {
    // HE11 transverse orders 0 and 2 are angularly orthogonal.
    const {E_V_m:E,H_A_m:H}=mode.harmonics_at_radius.clad;
    for (const i of [0,1]) {
      const j=2*i,A=tau*(a*1e-9/w)**2*edge.I[j]/base.K[j]**2;
      flux+=A*E[i]*H[i]/2;
      norm+=A*(E[i]**2/Z0+Z0*H[i]**2)/4;
    }
  } else {
    // Single order 1. q is the ratio of Z0 |H_t| to |E_t| outside.
    const q=mode.name==='TE01'?mode.n_eff:n_clad**2/mode.n_eff;
    flux=(1-mode.core_power_fraction)*edge.I[1]/base.I[1];
    norm=flux*(q+1/q)/2;
  }
  if (![flux,norm].every(positive)) throw new RangeError('unresolved modal tail');
  return {flux,norm};
}

function diskWindow(input,modes,gram,r) {
  const {radius_nm:R,exterior_norm_limit_W:B,source,quadrature_tolerance:tol=1e-4}=input.disk_window??{};
  if (!positive(R)||R<input.radius_nm||!positive(tol)||tol>=1||
      (B!==undefined&&(!Number.isFinite(B)||B<0||typeof source!=='string'||!source.trim())))
    throw new RangeError('need disk radius >= core, tolerance in (0,1) and a sourced nonnegative exterior norm limit');
  let area=0,input_norm_W=0;
  for (const {point_nm,weight_nm2,E_V_m:E,H_A_m:H} of input.samples) {
    if (Math.hypot(...point_nm)>R*(1+1e-14)) throw new RangeError('sample outside disk');
    area+=weight_nm2;
    input_norm_W+=weight_nm2*1e-18*((sq(E[0])+sq(E[1]))/Z0+Z0*(sq(H[0])+sq(H[1])))/4;
  }
  const weights=modes.map(m=>tailWeight(m,input.radius_nm,R,modes[0].n_clad));
  const area_relative_error=area/(Math.PI*R*R)-1;
  const max_gram_error=Math.max(...gram.flatMap((row,i)=>
    row.map((g,j)=>Math.abs(g-(i===j?1-weights[i].flux:0)))));
  if (![area_relative_error,input_norm_W,max_gram_error].every(Number.isFinite))
    throw new RangeError('unresolved sampled disk norm');
  const info={radius_nm:R,quadrature_tolerance:tol,input_norm_W,area_relative_error,max_gram_error,
    modal_tail_W:weights.map(v=>v.flux),modal_tail_norm_W:weights.map(v=>v.norm),
    exterior_norm_limit_W:B,source};
  if (Math.max(Math.abs(area_relative_error),max_gram_error)>tol)
    return {...info,status:'unresolved_quadrature'};
  if (B===undefined) return {...info,status:'missing_exterior_limit'};

  // For either sign, the restricted projection kernels are mutually
  // orthogonal on the exterior disk. Bessel's inequality bounds the
  // whole coefficient vector using the largest squared kernel norm.
  const bounds=weights.map(v=>Math.sqrt(B)*Math.sqrt(v.norm));
  const delta=Math.max(...bounds);
  const interval=P=>[Math.max(0,Math.sqrt(P)-delta)**2,(Math.sqrt(P)+delta)**2];
  const forward_W=interval(r.forward_W),backward_W=interval(r.backward_W);
  if (![...forward_W,...backward_W].every(Number.isFinite)) throw new RangeError('unresolved tail bounds');
  return {...info,status:'conditional',amplitude_error_sqrt_W:bounds,
    vector_error_sqrt_W:delta,forward_W,backward_W};
}

function sampled(input) {
  const {samples,source}=input;
  if (typeof source!=='string'||!source.trim()||!Array.isArray(samples)||!samples.length||
      samples.length>16384||!samples.every(s=>pair(s?.point_nm)&&positive(s.weight_nm2)&&
        [s.E_V_m,s.H_A_m].every(a=>Array.isArray(a)&&a.length>=2&&a.slice(0,2).every(pair))))
    throw new RangeError('need source and weighted points with both transverse E and H');
  const points_nm=samples.map(s=>s.point_nm);
  const modes=[0,Math.PI/2].map(polarization_rad=>fiberhe({...input,points_nm,polarization_rad}));
  const higher=input.include_higher?fiberhigher({...input,points_nm}):null;
  if (higher) modes.push(...higher.modes);
  const p=projection(modes.length);
  let input_net_W=0;
  // G[i][j] is the sampled integral of E_i cross H_j / 2.
  const gram=modes.map(()=>modes.map(()=>0));
  samples.forEach(({E_V_m:E,H_A_m:H,weight_nm2},l)=>{
    const area=weight_nm2*1e-18;
    for (let i=0;i<2;i++)
      input_net_W+=area*(E[0][i]*H[1][i]-E[1][i]*H[0][i])/2;
    modes.forEach((m,j)=>{
      const f=m.fields[l],e=f.E_V_m.map(z=>z[0]),h=f.H_A_m.map(z=>z[0]);
      p.add(E,H,e,h,j,area);
      modes.forEach((other,i)=>{
        const g=other.fields[l].H_A_m;
        gram[j][i]+=area*(e[0]*g[1][0]-e[1]*g[0][0])/2;
      });
    });
  });
  const r=p.result();
  const modal_window_W=gram.map((row,i)=>row[i]);
  const unassigned_net_W=input_net_W-r.forward_W+r.backward_W;
  if (![...gram.flat(),input_net_W,unassigned_net_W].every(Number.isFinite))
    throw new RangeError('unresolved sampled flux');
  const trace={source,input_net_W,modal_window_W,...r,unassigned_net_W};
  if (input.disk_window!==undefined) trace.disk_window=diskWindow(input,modes,gram,r);
  if (!higher) return {method:'weighted-HE11-trace',...trace};
  // Rows are projected modes, columns are unit forward excitations.
  // The antisymmetric part reveals spurious backward amplitudes.
  const response=sign=>gram.map((row,j)=>row.map((g,i)=>gram[i][j]/2+sign*g/2));
  const forward=response(1),backward=response(-1);
  const peak=(matrix,identity)=>Math.max(...matrix.flatMap((row,i)=>
    row.map((v,j)=>Math.abs(v-(i===j?identity:0)))));
  return {method:'weighted-fiber-trace',...trace,
    mode_names:['HE11_x','HE11_y',...higher.modes.map(m=>m.name)],
    higher_status:higher.status,single_mode:higher.single_mode,V:higher.V,
    cutoff_V:higher.cutoff_V,margin_V:higher.margin_V,
    beta_rad_per_nm:modes.map(m=>m.beta_rad_per_nm),
    window_response:{forward,backward,max_forward_error:peak(forward,1),
      max_backward_leakage:peak(backward,0)}};
}

// J0,J1,J2 by angular integral. For Fourier argument q the boundary
// Wronskian gives both radial integrals without a spatial cutoff.
function radial(m,q) {
  if (!(q<=120)) throw new RangeError('transverse Bessel argument exceeds 120');
  let a=0,b=0,c=0;
  const N=64+Math.ceil(q);
  for (let j=0;j<N;j++) {
    const x=Math.cos(Math.PI*(j+0.5)/N),v=Math.cos(q*x);
    a+=v;b+=x*Math.sin(q*x);c-=(2*x*x-1)*v;
  }
  a/=N;b/=N;c/=N;
  const {core,clad}=m.harmonics_at_radius;
  const E=[],H=[];
  for (let j=0;j<2;j++) {
    const l=2*j,J=j?c:a,d=j?q*b-2*c:-q*b;
    const den=q*q-m.u*m.u;
    // At q=u, use the derivative limit for the normalized core trace.
    const inner=Math.abs(den)<1e-8*m.u*m.u?
      (J*(1-(l/q)**2)+core.slope[j]*d/(q*q))/2:
      (core.slope[j]*J-d)/den;
    const outer=(d-clad.slope[j]*J)/(q*q+m.w*m.w);
    const area=(j?-1:1)*tau*(m.radius_nm*1e-9)**2;
    E.push(area*(core.E_V_m[j]*inner+clad.E_V_m[j]*outer));
    H.push(area*(core.H_A_m[j]*inner+clad.H_A_m[j]*outer));
  }
  return {E,H};
}

function pupil(input) {
  const {wavelength_nm,focus:f,center_nm:center=[0,0,0]}=input;
  if (!Array.isArray(center)||center.length!==3||!center.every(Number.isFinite)||
      f.points_nm!==undefined || f.wavelength_nm!==undefined ||
      !(f.ex?.length*f.ex?.[0]?.length<=8192))
    throw new RangeError('need center_nm and focus pupil without nested points or wavelength');
  const {tilt_xy=[0,0],max_relative_drop}=input;
  if (!pair(tilt_xy) || (max_relative_drop!==undefined &&
      (!Number.isFinite(max_relative_drop)||max_relative_drop<0||max_relative_drop>=1)))
    throw new RangeError('need direction cosines tilt_xy and optional max_relative_drop in [0,1)');
  const reference=focus({...f,wavelength_nm,points_nm:[center]});
  if (!positive(reference.pupil_power_w)) throw new RangeError('empty pupil');
  const m=fiberhe({...input,points_nm:[],polarization_rad:0});
  const {ex,ey,n=1,na,focal_length_nm:F}=f;
  const k=tau*n/wavelength_nm,M=ex[0].length;
  const span=(na/n)**2/(1+Math.sqrt((1-na/n)*(1+na/n)));
  function integrate(sub,origin=center,[tx,ty]=tilt_xy) {
    const t2=tx*tx+ty*ty;
    if (t2>0 && !(t2+(na/n)**2<1))
      throw new RangeError('tilt brings part of pupil to grazing or rear incidence');
    // Inverse shortest rotation from +z to the fiber normal, no roll.
    const tz=Math.sqrt(1-t2);
    function transverse(x,y,z) {
      const r=(tx*x+ty*y)/(1+tz)+z;
      return [x-tx*r,y-ty*r];
    }
    function rotate(field,axial) {
      for (let i=0;i<2;i++) {
        const [x,y]=transverse(field[0][i],field[1][i],axial[i]);
        field[0][i]=x;field[1][i]=y;
      }
    }
    const p=projection(),dc=span/(ex.length*sub);
    for (let i=0;i<ex.length*sub;i++) {
      const gap=(i+0.5)*dc,c=1-gap,s=Math.sqrt(gap*(2-gap));
      const ring=t2?null:radial(m,k*s*m.radius_nm);
      const w=k*F*Math.sqrt(c)*dc/(M*sub);
      for (let j=0;j<M*sub;j++) {
        const phi=tau*((j+0.5)/sub-0.5)/M,u=Math.cos(phi),v=Math.sin(phi);
        const x=ex[Math.floor(i/sub)][Math.floor(j/sub)],y=ey[Math.floor(i/sub)][Math.floor(j/sub)];
        const phase=k*(c*origin[2]-s*(u*origin[0]+v*origin[1]));
        function ray(A,B) {
          const r=A*x[0]+B*y[0],t=A*x[1]+B*y[1];
          return [w*(r*Math.sin(phase)+t*Math.cos(phase)),w*(t*Math.sin(phase)-r*Math.cos(phase))];
        }
        // Same aplanatic rotation, medium impedance and -i phase as focus.
        const z=n/376.730313;
        const E=[ray(1-gap*u*u,-gap*u*v),ray(-gap*u*v,1-gap*v*v)];
        const H=[ray(-z*gap*u*v,-z*(c+gap*v*v)),ray(z*(c+gap*u*u),z*gap*u*v)];
        let C=u*u-v*v,S=2*u*v,transform=ring;
        if (t2) {
          rotate(E,ray(s*u,s*v));
          rotate(H,ray(z*s*v,-z*s*u));
          const [dx,dy]=transverse(-s*u,-s*v,c),r2=dx*dx+dy*dy;
          transform=radial(m,k*Math.sqrt(r2)*m.radius_nm);
          C=r2?(dx*dx-dy*dy)/r2:1;
          S=r2?2*dx*dy/r2:0;
        }
        const {E:[a,b],H:[d,h]}=transform;
        p.add(E,H,[a+b*C,b*S],[-h*S,d+h*C],0,1);
        p.add(E,H,[b*S,a-b*C],[-d+h*C,h*S],1,1);
      }
    }
    return p.result();
  }
  const coarse=integrate(1),fine=integrate(2);
  const pupil_W=reference.pupil_power_w;
  let alignment;
  if (max_relative_drop!==undefined) {
    const baseline=[1,2].map(sub=>integrate(sub,[0,0,0],[0,0]).forward_W/pupil_W);
    const trial=[coarse.forward_W/pupil_W,fine.forward_W/pupil_W];
    if (![...baseline,...trial].every(Number.isFinite)) throw new RangeError('unresolved alignment ratios');
    const resolved=Math.min(...baseline)>Math.max(1e-14,Math.abs(baseline[1]-baseline[0]));
    const drops=resolved?trial.map((v,i)=>1-v/baseline[i]):[null,null];
    const drift=resolved?Math.abs(drops[1]-drops[0]):null;
    const status=!resolved||reference.diagnostics.phase_sampling_warning||
      Math.abs(drops[1]-max_relative_drop)<=drift?'unresolved':
      drops[1]<max_relative_drop?'within':'outside';
    alignment={centered_forward_to_pupil:baseline[1],centered_delta:baseline[1]-baseline[0],
      relative_drop:drops[1],drop_drift:drift,max_relative_drop,status};
  }
  return {method:'debye-HE11-projection',center_nm:center,tilt_xy,pupil_W,n_eff:m.n_eff,
    ...(alignment?{alignment}:{}),
    coarse,fine,forward_to_pupil:fine.forward_W/pupil_W,backward_to_pupil:fine.backward_W/pupil_W,
    net_to_pupil:(fine.forward_W-fine.backward_W)/pupil_W,
    forward_delta:(fine.forward_W-coarse.forward_W)/pupil_W,
    phase_sampling_warning:reference.diagnostics.phase_sampling_warning};
}

module.exports=function fiberport(input) {
  if (input.disk_window!==undefined&&input.samples===undefined) throw new RangeError('disk_window requires samples');
  if (input.include_higher!==undefined && (typeof input.include_higher!=='boolean'||
      (input.include_higher&&input.samples===undefined)))
    throw new RangeError('include_higher requires sampled E and H traces');
  if ((input.samples===undefined)===(input.focus===undefined) || input.points_nm!==undefined ||
      input.polarization_rad!==undefined || (input.samples!==undefined && [input.center_nm,input.tilt_xy,input.max_relative_drop].some(v=>v!==undefined)))
    throw new RangeError('give either focus or samples, both HE11 polarizations are projected');
  const result=input.samples!==undefined?sampled(input):pupil(input);
  return {wavelength_nm:input.wavelength_nm,radius_nm:input.radius_nm,
    n_core:input.n_core,n_clad:input.n_clad,...result};
};
