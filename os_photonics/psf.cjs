'use strict';

const positive=x=>Number.isFinite(x)&&x>0;
const vec3=x=>Array.isArray(x)&&x.length===3&&x.every(Number.isFinite);
const tau=2*Math.PI;

function axis(values) {
  if (!Array.isArray(values)||!values.length) throw Error('empty focal axis');
  let step=0;
  const weights=Array(values.length).fill(0);
  for (let i=0;i<values.length;i++) {
    if (!Number.isFinite(values[i])) throw Error('invalid focal coordinate');
    if (i>0) {
      const d=values[i]-values[i-1];
      if (!positive(d)) throw Error('focal axes must be strictly increasing');
      weights[i]+=d/2;
      weights[i-1]+=d/2;
      step=Math.max(step,d);
    }
  }
  return {weights,step};
}

module.exports=function psf({frame,source,points_m,area_m2,opd_m,amplitude,mask,
                             center_m,wavelength_nm,n=1,focal_length_m:f,x_m,y_m}) {
  if (frame!=='bench'||typeof source!=='string'||!source.trim()||!vec3(center_m))
    throw Error('expected bench frame, source and pupil center');
  if (![wavelength_nm,n,f].every(positive)) throw Error('invalid wavelength, index or focal length');
  const lambda=wavelength_nm*1e-9, scale=lambda*f/n;
  if (!positive(scale)) throw Error('unresolved focal scale');
  const width=axis(x_m), height=axis(y_m);
  const count=points_m?.length;
  const aligned=a=>Array.isArray(a)&&a.length===count;
  if (!Array.isArray(points_m)||!count||!aligned(area_m2)||!aligned(opd_m)||
      (amplitude!==undefined&&!aligned(amplitude))||(mask!==undefined&&!aligned(mask)))
    throw Error('inconsistent pupil samples');

  let open=0, used=0, l1=0, l2=0, radius=0;
  let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
  const pupil=[],missing_indices=[];
  for (let i=0;i<count;i++) {
    const point=points_m[i], area=area_m2[i], path=opd_m[i];
    const amp=amplitude===undefined?1:amplitude[i];
    if (!vec3(point)||point[2]!==center_m[2]||!positive(area)||
        (path!==null&&!Number.isFinite(path))||!Number.isFinite(amp)||amp<0||
        (mask!==undefined&&typeof mask[i]!=='boolean')) throw Error('invalid coplanar pupil data');
    if ((mask&&!mask[i])||amp===0) continue;
    open+=area;
    if (path===null) { missing_indices.push(i); continue; }
    used+=area;
    l1+=area*amp;
    l2+=area*amp*amp;
    const x=point[0]-center_m[0], y=point[1]-center_m[1];
    xmin=Math.min(xmin,x);
    xmax=Math.max(xmax,x);
    ymin=Math.min(ymin,y);
    ymax=Math.max(ymax,y);
    radius=Math.max(radius,Math.hypot(x,y));
    pupil.push({x,y,weight:area*amp,cycles:(path%lambda)/lambda});
  }
  if (![used,open,l1,l2].every(positive)) throw Error('no resolved illuminated aperture');
  const ideal=l1/Math.sqrt(l2)/scale;
  if (!positive(ideal*ideal)) throw Error('unresolved ideal intensity');

  // Fraunhofer field normalized to the ideal on-axis amplitude first.
  // The focal density then uses the continuous Parseval normalization.
  function evaluate(X,Y) {
    let re=0,im=0;
    for (const {x,y,weight,cycles} of pupil) {
      const phase=tau*(cycles-(x*X+y*Y)/scale);
      re+=weight*Math.cos(phase);
      im+=weight*Math.sin(phase);
    }
    re/=l1;
    im/=l1;
    const ratio=re*re+im*im;
    const density=ratio*ideal*ideal;
    if (!Number.isFinite(density)) throw Error('unresolved PSF integral');
    return {field:[re*ideal,im*ideal],density,ratio};
  }
  const axial_strehl=evaluate(0,0).ratio;
  let peak=-1,ix=0,iy=0,window=0;
  const field_per_m=[], psf_per_m2=[];
  for (let j=0;j<y_m.length;j++) {
    const fields=[],densities=[];
    for (let i=0;i<x_m.length;i++) {
      const {field,density,ratio}=evaluate(x_m[i],y_m[j]);
      fields.push(field);
      densities.push(density);
      window+=density*width.weights[i]*height.weights[j];
      if (ratio>peak) { peak=ratio; ix=i; iy=j; }
    }
    field_per_m.push(fields);
    psf_per_m2.push(densities);
  }
  const stepX=width.step*(xmax-xmin)/scale, stepY=height.step*(ymax-ymin)/scale;
  const maxX=Math.max(Math.abs(x_m[0]),Math.abs(x_m.at(-1)));
  const maxY=Math.max(Math.abs(y_m[0]),Math.abs(y_m.at(-1)));
  const pupil_ratio=radius/f, field_ratio=Math.hypot(maxX,maxY)/f;
  if (![stepX,stepY,window,pupil_ratio,field_ratio].every(Number.isFinite))
    throw Error('unresolved PSF diagnostics');
  return {source,frame,wavelength_nm,n,focal_length_m:f,phase_reference:'psf',
    status:missing_indices.length?'partial_pupil':'sampled',
    missing_indices,used_area_m2:used,coverage:used/open,
    x_m,y_m,field_per_m,psf_per_m2,ideal_peak_per_m2:ideal*ideal,
    axial_strehl,sampled_strehl:peak,peak_xy_m:[x_m[ix],y_m[iy]],
    window_fraction:x_m.length>1&&y_m.length>1?window:null,
    diagnostics:{peak_on_edge:ix===0||iy===0||ix===x_m.length-1||iy===y_m.length-1,
      max_fringe_step_cycles:[stepX,stepY],focal_undersampling:stepX>0.5||stepY>0.5,
      max_pupil_radius_over_f:pupil_ratio,max_field_radius_over_f:field_ratio}};
};
