"use strict";
const film=require("./film.cjs");
const substrate=require("./substrate2d.cjs");
const pi=Math.PI;
const positive=x=>Number.isFinite(x)&&x>0;
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],s)=>[s*a,s*b];
const div=([a,b],[c,d])=>[(a*c+b*d)/(c*c+d*d),(b*c-a*d)/(c*c+d*d)];
const phase=x=>[Math.cos(x),Math.sin(x)];
const separation=(a,b)=>Math.hypot(...sub(a,b));

// Integral of exp(i (u+iv)t) on 0..d, including the removable u=v=0.
function interval(u,v,d) {
  if (u===0&&v===0) return [d,0];
  const x=u*d,y=-v*d;
  const a=Math.expm1(y)*Math.cos(x)-2*Math.sin(x/2)**2;
  return div([a,Math.exp(y)*Math.sin(x)],[-v,u]);
}

// Exact first contrast derivative with no real-space tessellation.
// a,b are half width and half height in host radians.
function continuum(a,b,m,multiplier) {
  const r=(m-1)/(m+1),M=m*m,U=Math.sqrt((m-1)*(m+1));
  const E=sub(phase(-b),scale(phase(b),r));
  // Subtract -2 E q²/(1+q²) and restore its sine transform analytically.
  // The high-q remainder before the sinc factor is O(q^-4).
  let value=scale(E,-Math.exp(-a)),nodes=0;
  function integrand(w,v) {
    const [u,h]=w;
    const F=mul(E,add(interval(u-1,h,b),interval(u+1,h,b)));
    const B=mul(scale(phase(u*b),Math.exp(-h*b)),
      sub(interval(u-1,h,2*b),scale(interval(u+1,h,2*b),r)));
    const rp=div(sub(scale(w,M),v),add(scale(w,M),v));
    return mul([-h,u],sub(F,mul(rp,B)));
  }
  function visit(q,w,v,weight) {
    const response=integrand(w,v);
    const residual=add(response,scale(E,2*q*q/(1+q*q)));
    value=add(value,scale(residual,weight*Math.sin(q*a)/(pi*q)));
    nodes++;
  }
  // Smooth the two light lines, then integrate the tail using
  // t = Im(v). Keep both the phase step and near-origin step small.
  substrate.integrate(pi/2,multiplier*Math.ceil(6+a+b),(t,W)=>{
    const q=Math.sin(t),u=Math.cos(t);
    visit(q,[u,0],[Math.hypot(U,u),0],W*u);
  });
  if (U) substrate.integrate(pi/2,multiplier*Math.ceil(6+m*(a+b)),(t,W)=>{
    const h=U*Math.sin(t),v=U*Math.cos(t),q=Math.hypot(1,h);
    visit(q,[0,h],[v,0],W*h*v/q);
  });
  const end=multiplier*Math.max(64,22/b);
  const panels=Math.ceil(end*multiplier*Math.max(1,a/pi));
  substrate.integrate(end,panels,(t,W)=>{
    const q=Math.hypot(m,t);
    visit(q,[0,Math.hypot(U,t)],[0,t],W*t/q);
  });
  return {slope:value,nodes,tail_end:end,plane:scale(integrand([1,0],[m,0]),.5)};
}

function difference(field,delta) {
  const slope=h=>scale(sub(field(h),field(-h)),.5/h);
  const coarse=slope(delta),fine=slope(delta/2);
  return {slope:fine,step_change:separation(fine,coarse)};
}

module.exports=function striplimit({wavelength_nm,substrate_n,background_n=1,
    width_nm,thickness_nm,depth_cells,tm_cell="point",panels=6,contrast_step=1e-4,atol=1e-5}) {
  const k=2*pi*background_n/wavelength_nm,m=substrate_n/background_n;
  const a=k*width_nm/2,b=k*thickness_nm/2;
  if (![wavelength_nm,background_n,substrate_n,width_nm,thickness_nm].every(positive)||
      m<1||m>4||!(b>=.05&&b<=3&&a>=.05&&a<=40)||
      !(contrast_step>=1e-6&&contrast_step<=.01)||!Number.isFinite(contrast_step)||!positive(atol))
    throw Error("require 1 ≤ index ratio ≤ 4, half height .05..3 and half width .05..40 radians");
  const index=t=>background_n*Math.sqrt(1+t);
  const plane=difference(t=>{
    const n=index(t);
    const layer=film({wavelength_nm,incident_n:background_n,substrate_n,polarization:"p",
      layers:[{n,thickness_nm}]}).fields[0];
    const travel=phase(b*n/background_n);
    // film's input reference is the top of the strip, z=-thickness.
    return mul(phase(-2*b),mul(travel,add(layer.forward_left,layer.backward_right)));
  },contrast_step);
  const coarse=continuum(a,b,m,1),strip=continuum(a,b,m,2);
  const quadrature_change=separation(strip.slope,coarse.slope);
  plane.spectral_slope=strip.plane;
  plane.spectral_error=separation(plane.slope,strip.plane);
  delete strip.plane;
  const width_bias=sub(strip.slope,plane.slope);
  const output={contrast_step,plane,strip:{...strip,quadrature_change},width_bias,
    width_error:Math.hypot(...width_bias)};
  if (depth_cells!==undefined) {
    const pitch_nm=thickness_nm/depth_cells,ratio=width_nm/pitch_nm,nx=Math.round(ratio);
    if (!Number.isInteger(depth_cells)||depth_cells<1||depth_cells%2!==1||
        Math.abs(ratio-nx)>1e-10||nx%2!==1||nx*depth_cells>128)
      throw Error("require odd height and width cell counts with at most 128 total");
    let solver_change=0,resolved=true;
    const grid=difference(t=>{
      const model=substrate({wavelength_nm,background_n,substrate_n,pitch_nm,panels,
        indices:Array.from({length:depth_cells},()=>Array(nx).fill(index(t))),
        gap_nm:0,polarization:"TM",tm_cell});
      resolved=resolved&&model.status==="computed";
      solver_change=Math.max(solver_change,model.diagnostics.field_change);
      return model.Ex[(depth_cells-1)/2][(nx-1)/2];
    },contrast_step);
    const mesh_bias=sub(grid.slope,strip.slope);
    output.grid={...grid,tm_cell,pitch_nm,width_cells:nx,depth_cells,panels,resolved,
      solver_change_over_step:2*solver_change/contrast_step,mesh_bias,
      mesh_error:Math.hypot(...mesh_bias),total_bias:sub(grid.slope,plane.slope)};
  }
  const consistency=Math.max(plane.step_change,plane.spectral_error,quadrature_change,
    output.grid?.step_change??0,output.grid?.solver_change_over_step??0);
  if (!Number.isFinite(consistency)) throw Error("nonfinite slope");
  const status=consistency<=atol&&output.grid?.resolved!==false?"computed":"unresolved";
  return {...output,status,consistency,atol};
};
