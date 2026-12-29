"use strict";

const voxeliter=require("./voxeliter.cjs");
const detector=require("./detector.cjs");
const tau=2*Math.PI;
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const positive=v=>Number.isFinite(v)&&v>0;
const unit=v=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite)&&
  Math.abs(Math.hypot(...v)-1)<1e-12;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite);
const abs2=([a,b])=>a*a+b*b;
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const add=([a,b],[c,d])=>[a+c,b+d];
const project=(a,x,y)=>add(mul([a[0][0],-a[0][1]],x),mul([a[1][0],-a[1][1]],y));

// Gauss-Legendre integration on [-1,1]. Newton iteration uses Legendre polynomials by recurrence.
function quadrature(n) {
  return Array.from({length:n},(_,i) => {
    let x = Math.cos(Math.PI*(i+0.75)/(n+0.5))
    for (let j=0; j<30; j++) {
      let P = 1, prev = 0
      for (let l=1; l<=n; l++) {
        const next = ((2*l-1)*x*P-(l-1)*prev)/l
        prev = P
        P = next
      }
      const derivative = n*(prev-x*P)/(1-x*x)
      if (Math.abs(P/derivative)<2e-15) {
        return {mu:x,weight:2/((1-x*x)*derivative**2)}
      }
      x -= P/derivative
    }
    throw new RangeError('Angular quadrature did not converge')
  })
}


function spacing(axis) {
  if (!Array.isArray(axis)||axis.length<2||!axis.every(Number.isFinite))
    throw Error("expected at least two image coordinates per axis");
  let step=0;
  for (let i=1;i<axis.length;i++) {
    const d=axis[i]-axis[i-1];
    if (!positive(d)) throw Error("image coordinates must increase");
    step=Math.max(step,d);
  }
  return step;
}

module.exports=function scatterimage({source,device,axis,x_axis,na,magnification:M,
    irradiance_W_m2:I,x_m,y_m,analyzer,detector:geometry,cone_polar:n=6,cone_azimuth:m=12}) {
  const host=device?.background_n??1;
  if (typeof source!=="string"||!source.trim()||device?.task!=="voxeliter"||
      !positive(host)||!positive(I)||!positive(na)||na>host||!positive(M)||na>=M*host||
      !unit(axis)||!unit(x_axis)||Math.abs(dot(axis,x_axis))>1e-12)
    throw Error("expected voxeliter, source, irradiance, orthogonal unit axes and valid NA/magnification");
  if (analyzer!==undefined&&(!Array.isArray(analyzer)||analyzer.length!==2||
      !analyzer.every(pair)||Math.abs(abs2(analyzer[0])+abs2(analyzer[1])-1)>1e-12))
    throw Error("expected a unit complex analyzer vector");
  const sx=spacing(x_m),sy=spacing(y_m);
  if (!Number.isInteger(n)||n<2||n>48||!Number.isInteger(m)||m<3||m>96||
      x_m.length*y_m.length>65536||4*n*m*x_m.length*y_m.length>1e7) throw Error("invalid or oversized angular/image grid");
  const solve=voxeliter({...device,fields:false});
  const {status,budget,residual,iterations,diagnostics,scattering_nm2,balance_error_nm2}=solve;
  const optical={status,budget,residual,iterations,diagnostics,scattering_nm2,balance_error_nm2};
  if (status!=="converged") return {status:"source_unresolved",source,optical};

  const y_axis=cross(axis,x_axis),ratio=na/host;
  const cmin=Math.sqrt(1-ratio**2);
  const height=ratio**2/((1+cmin)*(1+Math.sqrt(cmin)));
  const k=tau*host/device.wavelength_nm; // inverse nm
  const frequency=k*1e9/M;
  const scale=Math.sqrt(I)*1e-9*frequency/tau;
  const rays=[];
  // Integrate in sqrt(cos theta) to resolve the rim apodization at NA=n.
  // The moment phases use the solver's origin. Transport e_theta,e_phi
  // into radial and azimuthal pupil vectors before the coherent sum.
  function image(polar,azimuth,shift) {
    rays.length=0;
    let collected_nm2=0,selected_nm2=0;
    for (const {mu,weight} of quadrature(polar)) {
      const t=height*(1-mu)/2, root=1-t, c=root*root;
      const s=Math.sqrt(t*(2-t)*(1+c));
      const w=height*weight*root*tau/azimuth;
      for (let j=0;j<azimuth;j++) {
        const phi=tau*(j+shift)/azimuth, a=Math.cos(phi), b=Math.sin(phi);
        const radial=x_axis.map((v,l)=>a*v+b*y_axis[l]);
        const u=axis.map((v,l)=>c*v+s*radial[l]);
        const p=axis.map((v,l)=>c*radial[l]-s*v);
        const q=x_axis.map((v,l)=>-b*v+a*y_axis[l]);
        const re=[0,0,0], im=[0,0,0];
        for (const {center_nm,moment_nm3} of solve.moments) {
          const angle=-k*dot(u,center_nm), C=Math.cos(angle), S=Math.sin(angle);
          for (let l=0;l<3;l++) {
            const [r,i]=moment_nm3[l];
            re[l]+=C*r-S*i;
            im[l]+=S*r+C*i;
          }
        }
        const rotate=v=>{
          const P=k*k*dot(p,v), S=k*k*dot(q,v);
          return [a*P-b*S,b*P+a*S];
        };
        const [xr,yr]=rotate(re), [xi,yi]=rotate(im);
        const X=[xr,xi], Y=[yr,yi], power=abs2(X)+abs2(Y);
        collected_nm2+=w*power;
        selected_nm2+=w*(analyzer?abs2(project(analyzer,X,Y)):power);
        rays.push({fx:frequency*s*a,fy:frequency*s*b,xr,xi,yr,yi,factor:w*root*scale});
      }
    }
    const stokes=[],intensity=[],amplitudes=[];
    for (const y of y_m) {
      const row=[],values=[],fields=[];
      for (const x of x_m) {
        let A=0,B=0,C=0,D=0;
        for (const ray of rays) {
          const phase=-(ray.fx*x+ray.fy*y);
          const c=ray.factor*Math.cos(phase), s=ray.factor*Math.sin(phase);
          A+=c*ray.xr-s*ray.xi;
          B+=s*ray.xr+c*ray.xi;
          C+=c*ray.yr-s*ray.yi;
          D+=s*ray.yr+c*ray.yi;
        }
        const px=A*A+B*B, py=C*C+D*D;
        fields.push([[A,B],[C,D]]);
        row.push([px+py,px-py,2*(A*C+B*D),2*(B*C-A*D)]);
        values.push(analyzer?abs2(project(analyzer,[A,B],[C,D])):px+py);
      }
      amplitudes.push(fields);
      stokes.push(row);
      intensity.push(values);
    }
    return {collected_nm2,selected_nm2,stokes,intensity,amplitudes};
  }
  const fine=image(2*n,2*m,.5);
  function change(other) {
    let max_stokes_W_m2=0, max_selected_W_m2=0;
    for (let j=0;j<y_m.length;j++) for (let i=0;i<x_m.length;i++) {
      max_selected_W_m2=Math.max(max_selected_W_m2,Math.abs(fine.intensity[j][i]-other.intensity[j][i]));
      for (let l=0;l<4;l++) max_stokes_W_m2=Math.max(max_stokes_W_m2,
        Math.abs(fine.stokes[j][i][l]-other.stokes[j][i][l]));
    }
    return {max_stokes_W_m2,max_selected_W_m2,
      collected_nm2:Math.abs(fine.collected_nm2-other.collected_nm2),
      selected_nm2:Math.abs(fine.selected_nm2-other.selected_nm2)};
  }
  const changes={polar:change(image(n,2*m,.5)),azimuth:change(image(2*n,m,0))};
  const {collected_nm2,selected_nm2,stokes:stokes_W_m2,intensity:irradiance_W_m2}=fine;
  const collected_W=I*1e-18*collected_nm2, selected_W=I*1e-18*selected_nm2;
  const step_limit_m=device.wavelength_nm*1e-9*M/(4*na);
  if (!positive(step_limit_m)||![collected_W,selected_W,step_limit_m,...Object.values(changes).flatMap(Object.values)]
       .every(Number.isFinite)) throw Error("unresolved field or angular integral");
  const focal_undersampling=Math.max(sx,sy)>step_limit_m;
  const result={source,status:selected_W?"sampled":"dark",optical,axis,x_axis,y_axis,
    collected_nm2,selected_nm2,collected_W,selected_W,x_m,y_m,stokes_W_m2,irradiance_W_m2,
    field_sqrt_W_per_m:fine.amplitudes,
    diagnostics:{changes,polar:2*n,azimuth:2*m,step_limit_m,focal_undersampling,
      image_sine:ratio/M,excess_nm2:Math.max(0,collected_nm2-scattering_nm2)}};
  if (geometry!==undefined) {
    const psf_per_m2=irradiance_W_m2.map(row=>row.map(v=>selected_W?v/selected_W:0));
    const psf={x_m,y_m,psf_per_m2,status:result.status,diagnostics:{focal_undersampling}};
    result.detector=detector({...geometry,source,psf,power_W:selected_W});
  }
  return result;
};
