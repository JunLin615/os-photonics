"use strict";
const coatedsphere=require("./coatedsphere.cjs");
const scatterimage=require("./scatterimage.cjs");
const shellgrid=require("./shellgrid.cjs");
const detector=require("./detector.cjs");
const pi=Math.PI;
const positive=v=>Number.isFinite(v)&&v>0;
const norm=([r,i])=>r*r+i*i;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite);
const sum=(a,b,s=1)=>[a[0]+s*b[0],a[1]+s*b[1]];
const scale=([r,i],v)=>[v*r,v*i];
const project=([[a,b],[c,d]],[x,y],[u,v])=>[a*x+b*y+c*u+d*v,a*y-b*x+c*v-d*u];

// Only J0 and J2 survive the azimuthal integral. Limit cancellation
// and truncate after both power series have passed their largest term.
function bessel(x) {
  if (!(x>=0&&x<=12)) throw Error("image radius exceeds Bessel series range");
  const z=x*x/4;
  let a=1,b=z/2,j0=a,j2=b;
  for (let m=1;m<=48;m++) {
    a*=-z/(m*m);
    b*=-z/(m*(m+2));
    j0+=a; j2+=b;
    if (Math.abs(a)+Math.abs(b)<1e-17) return [j0,j2];
  }
  throw Error("unresolved Bessel sum");
}

function compare(image,reference) {
  let max_field_sqrt_W_per_m=0,pixel_l1_W=0;
  image.field_sqrt_W_per_m.forEach((row,j)=>row.forEach((field,i)=>{
    const ref=reference.field_sqrt_W_per_m[j][i];
    max_field_sqrt_W_per_m=Math.max(max_field_sqrt_W_per_m,
      Math.hypot(...sum(field[0],ref[0],-1),...sum(field[1],ref[1],-1)));
  }));
  image.detector.pixel_covered_W.forEach((row,j)=>row.forEach((p,i)=>{
    pixel_l1_W+=Math.abs(p-reference.detector.pixel_covered_W[j][i]);
  }));
  return {max_field_sqrt_W_per_m,pixel_l1_W,
    collected_W:image.collected_W-reference.collected_W,
    selected_W:image.selected_W-reference.selected_W,
    covered_active_W:image.detector.covered_active_W-reference.detector.covered_active_W};
}

module.exports=function shellimage({source,sphere,na,magnification:M,irradiance_W_m2:I,
    x_m,y_m,analyzer,detector:geometry,intervals:n=16,cone_polar,cone_azimuth}) {
  const host=sphere?.background_n??1, ratio=na/host;
  const valid=a=>Array.isArray(a)&&a.length>=2&&
    a.every((x,i)=>Number.isFinite(x)&&(!i||positive(x-a[i-1])));
  if (typeof source!=="string"||!source.trim()||!positive(sphere?.wavelength_nm)||
      !positive(host)||!positive(na)||ratio>1||!positive(M)||ratio>=M||!positive(I)||
      !valid(x_m)||!valid(y_m)||!geometry||!Number.isInteger(n)||n<4||n>128||n%2||
      x_m.length*y_m.length>16384||3*n*x_m.length*y_m.length>2e6)
    throw Error("invalid imaging parameters or excessive image grid");
  if (analyzer!==undefined&&(!Array.isArray(analyzer)||analyzer.length!==2||
      !analyzer.every(pair)||Math.abs(norm(analyzer[0])+norm(analyzer[1])-1)>1e-12))
    throw Error("expected unit Jones analyzer");
  const k=2*pi*host/sphere.wavelength_nm, frequency=k*1e9/M;
  const cmin=Math.sqrt(1-ratio**2), height=ratio**2/((1+cmin)*(1+Math.sqrt(cmin)));
  const step_limit_m=sphere.wavelength_nm*1e-9*M/(4*na);
  const focal_undersampling=[x_m,y_m].some(a=>a.some((v,i)=>i&&v-a[i-1]>step_limit_m));
  const nodes=Array.from({length:2*n+1},(_,i)=>{
    const t=i*height/(2*n),root=1-t;
    const sine=Math.sqrt(t*(2-t)*(1+root*root));
    return {sine,root,angle:Math.atan2(sine,root*root)*180/pi};
  });
  const optical=coatedsphere({...sphere,angles_deg:nodes.map(v=>v.angle)});
  if (optical.warnings.length) return {source,status:"source_unresolved",optical};

  function image(intervals) {
    // Composite Simpson in 1-sqrt(cos θ). The pupil Jones field in nm
    // is (P + Q cos 2φ, Q sin 2φ). Incoming light is x polarized.
    let x_nm2=0,y_nm2=0;
    const rays=Array.from({length:intervals+1},(_,i)=>{
      const j=i*(2*n/intervals);
      const {root,sine}=nodes[j],{S1,S2}=optical.angular[j];
      const convert=([r,v])=>[-v/(2*k),r/(2*k)];
      const P=convert(sum(S2,S1)),Q=convert(sum(S2,S1,-1));
      const w=2*pi*2*root*height/(3*intervals)*(!i||i===intervals?1:i%2?4:2);
      x_nm2+=w*(norm(P)+norm(Q)/2);
      y_nm2+=w*norm(Q)/2;
      const factor=w*root*Math.sqrt(I)*1e-9*frequency/(2*pi);
      return {P:scale(P,factor),Q:scale(Q,factor),freq:sine*frequency};
    });
    const collected_nm2=x_nm2+y_nm2;
    const selected_nm2=analyzer?norm(analyzer[0])*x_nm2+norm(analyzer[1])*y_nm2:collected_nm2;
    const collected_W=I*1e-18*collected_nm2,selected_W=I*1e-18*selected_nm2;
    const field_sqrt_W_per_m=y_m.map(y=>x_m.map(x=>{
      const r=Math.hypot(x,y),u=r?x/r:0,v=r?y/r:0;
      let A=[0,0],B=[0,0];
      for (const {P,Q,freq} of rays) {
        const [j0,j2]=bessel(freq*r);
        A=sum(A,P,j0);
        B=sum(B,Q,-j2);
      }
      return [sum(A,B,u*u-v*v),scale(B,2*u*v)];
    }));
    const irradiance_W_m2=field_sqrt_W_per_m.map(row=>row.map(([X,Y])=>
      analyzer?norm(project(analyzer,X,Y)):norm(X)+norm(Y)));
    if (![collected_W,selected_W,step_limit_m,...irradiance_W_m2.flat()].every(Number.isFinite))
      throw Error("unresolved image");
    const status=selected_W?"sampled":"dark";
    const psf_per_m2=irradiance_W_m2.map(row=>row.map(v=>selected_W?v/selected_W:0));
    const psf={x_m,y_m,psf_per_m2,status,diagnostics:{focal_undersampling}};
    return {source,status,intervals,collected_nm2,selected_nm2,x_nm2,y_nm2,collected_W,
      selected_W,field_sqrt_W_per_m,irradiance_W_m2,x_m,y_m,
      detector:detector({...geometry,psf,source,power_W:selected_W})};
  }
  const fine=image(2*n);
  const diagnostics={step_limit_m,focal_undersampling,polar_change:compare(fine,image(n)),
    image_sine:ratio/M,excess_nm2:Math.max(0,fine.collected_nm2-optical.scattering_nm2)};
  const result={...fine,optical,diagnostics};
  if (sphere.diameter_cells!==undefined) {
    const grid=shellgrid(sphere);
    result.grid={status:grid.status,geometry:grid.geometry,differences:grid.differences,
      ordered:grid.ordered.status,separate:grid.separate?.status};
    if (grid.status==="computed") {
      const sampled=scatterimage({source,device:grid.ordered.device,na,magnification:M,
        irradiance_W_m2:I,axis:[0,0,1],x_axis:[1,0,0],x_m,y_m,detector:geometry,
        analyzer,cone_polar,cone_azimuth});
      result.voxel_image=sampled;
      if (sampled.status!=="source_unresolved") result.voxel_difference=compare(sampled,fine);
    }
  }
  return result;
};
