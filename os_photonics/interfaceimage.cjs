"use strict";
const interfacebody=require("./interfacebody.cjs");
const detector=require("./detector.cjs");
const pi=Math.PI, tau=2*pi;
const positive=x=>Number.isFinite(x)&&x>0;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite);
const norm=([a,b])=>a*a+b*b;
const scale=([a,b],x)=>[a*x,b*x];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const conj=([a,b])=>[a,-b];
const div=(x,y)=>scale(mul(x,conj(y)),1/norm(y));
const phase=t=>[Math.cos(t),Math.sin(t)];
// Eight-point Gauss-Legendre on each of N panels.
function integrate(end,N,visit) {
  const half=end/(2*N);
  for (let j=0;j<N;j++) for (const [node,weight] of [
    [.1834346424956498,.362683783378362],
    [.525532409916329,.3137066458778873],
    [.7966664774136267,.2223810344533745],
    [.9602898564975363,.1012285362903763]]) {
    for (const sign of [-1,1]) visit(half*(2*j+1+sign*node),half*weight);
  }
}


module.exports=function interfaceimage({source,body,na,inner_na=0,magnification:M,
    irradiance_W_m2:I,x_m,y_m,analyzer,detector:geometry,radial_panels:N=3,azimuth_nodes:L=16}) {
  const host=body?.background_n??1,glass=body?.substrate_n;
  const axis=a=>Array.isArray(a)&&a.length>=2&&
    a.every((x,i)=>Number.isFinite(x)&&(!i||positive(x-a[i-1])));
  if (typeof source!=="string"||!source.trim()||!positive(glass)||!positive(I)||!positive(M)||!positive(na)||
      !Number.isFinite(inner_na)||inner_na<0||inner_na>=na||na>glass||na>=M*glass||
      !axis(x_m)||!axis(y_m)||!Number.isInteger(N)||N<1||N>48||
      !Number.isInteger(L)||L<6||L>96||x_m.length*y_m.length>16384||
      64*N*L*x_m.length*y_m.length>2e7) throw Error("invalid or oversized pupil and image grid");
  if (analyzer!==undefined&&(!Array.isArray(analyzer)||analyzer.length!==2||
      !analyzer.every(pair)||Math.abs(norm(analyzer[0])+norm(analyzer[1])-1)>1e-12))
    throw Error("expected a unit Jones analyzer");
  const optical=interfacebody(body);
  if (optical.status!=="computed") return {status:"source_unresolved",source,optical};
  const k=tau*host/body.wavelength_nm,m=glass/host,U=Math.sqrt((m-1)*(m+1));
  const K=k*m*1e9/M, kh=k*body.height_nm;
  const [px,py,pz]=optical.moment_nm3;
  const selected=(x,y)=>analyzer?
    norm(add(mul(conj(analyzer[0]),x),mul(conj(analyzer[1]),y))):norm(x)+norm(y);
  const lo=inner_na/host,hi=na/host;
  function render(panels,count,shift) {
    let ordinary_nm2=0,supercritical_nm2=0,selected_nm2=0;
    const rays=[];
    // w and v are longitudinal wavenumbers divided by the host k.
    // Phase reference at z=0, with the dipole h above it.
    function ring(w,v,q,weight,evanescent) {
      const transport=scale(phase(kh*w[0]),Math.exp(-kh*w[1])*k*k*Math.sqrt(m));
      const S=mul(transport,div([2*v,0],add([v,0],w)));
      const P=mul(transport,div([2*m*v,0],add([v,0],scale(w,m*m))));
      const dw=tau*weight/count,frequency=K*q/m;
      const factor=dw*Math.sqrt(v/m)*Math.sqrt(I)*1e-9*K/tau;
      for (let i=0;i<count;i++) {
        const angle=tau*(i+shift)/count,a=Math.cos(angle),b=Math.sin(angle);
        const radial=add(scale(px,a),scale(py,b));
        const tangential=add(scale(px,-b),scale(py,a));
        const R=mul(P,add(mul(w,radial),scale(pz,q))),T=mul(S,tangential);
        const X=add(scale(R,a),scale(T,-b)),Y=add(scale(R,b),scale(T,a));
        const power=dw*(norm(X)+norm(Y));
        if (evanescent) supercritical_nm2+=power;
        else ordinary_nm2+=power;
        selected_nm2+=dw*selected(X,Y);
        rays.push([frequency*a,frequency*b,...scale(X,factor),...scale(Y,factor)]);
      }
    }
    // Integrate d(cos theta_substrate), resolving the critical circle
    // and the square-root apodization at grazing incidence separately.
    if (lo<1) {
      const end=Math.min(1,hi),a=Math.sqrt((1-end)*(1+end));
      const b=Math.sqrt((1-lo)*(1+lo)),span=(end-lo)*(end+lo)/(b+a);
      integrate(1,panels,(x,W)=>{
        const w=a+span*x*x,v=Math.hypot(U,w);
        const q=Math.sqrt(lo*lo+span*(1-x*x)*(b+w));
        ring([w,0],v,q,W*2*x*span*w/(m*v),false);
      });
    }
    if (hi>1) {
      const angle=q=>Math.atan2(Math.sqrt((q-1)*(q+1)),Math.sqrt((m-q)*(m+q)));
      const end=angle(hi),span=end-angle(Math.max(1,lo));
      integrate(1,panels,(x,W)=>{
        const t=end-span*x*x,u=U*Math.sin(t),v=U*Math.cos(t);
        ring([0,u],v,Math.hypot(1,u),W*2*x*span*u/m,true);
      });
    }
    const field=y_m.map(y=>x_m.map(x=>{
      let A=0,B=0,C=0,D=0;
      for (const [fx,fy,a,b,c,d] of rays) {
        const t=-(fx*x+fy*y),s=Math.sin(t),u=Math.cos(t);
        A+=a*u-b*s; B+=b*u+a*s; C+=c*u-d*s; D+=d*u+c*s;
      }
      return [[A,B],[C,D]];
    }));
    const intensity=field.map(row=>row.map(([X,Y])=>selected(X,Y)));
    return {field,intensity,ordinary_nm2,supercritical_nm2,
      collected_nm2:ordinary_nm2+supercritical_nm2,selected_nm2};
  }
  const fine=render(2*N,2*L,.5);
  function compare(other) {
    let max_field_sqrt_W_per_m=0,max_selected_W_m2=0;
    fine.field.forEach((row,j)=>row.forEach(([[a,b],[c,d]],i)=>{
      const [[e,f],[g,h]]=other.field[j][i];
      max_field_sqrt_W_per_m=Math.max(max_field_sqrt_W_per_m,Math.hypot(a-e,b-f,c-g,d-h));
      max_selected_W_m2=Math.max(max_selected_W_m2,Math.abs(fine.intensity[j][i]-other.intensity[j][i]));
    }));
    return {max_field_sqrt_W_per_m,max_selected_W_m2,
      ordinary_nm2:fine.ordinary_nm2-other.ordinary_nm2,
      supercritical_nm2:fine.supercritical_nm2-other.supercritical_nm2};
  }
  const radial=compare(render(N,2*L,.5)),azimuth=compare(render(2*N,L,0));
  const step_limit_m=body.wavelength_nm*1e-9*M/(4*na);
  const focal_undersampling=[x_m,y_m].some(a=>a.some((x,i)=>i&&x-a[i-1]>step_limit_m));
  const {field:field_sqrt_W_per_m,intensity:irradiance_W_m2,...powers}=fine;
  const stokes_W_m2=field_sqrt_W_per_m.map(row=>row.map(([x,y])=>{
    const [re,im]=mul(x,conj(y));
    return [norm(x)+norm(y),norm(x)-norm(y),2*re,2*im];
  }));
  const collected_W=powers.collected_nm2*I*1e-18,selected_W=powers.selected_nm2*I*1e-18;
  if (![step_limit_m,collected_W,selected_W,...Object.values(radial),...Object.values(azimuth),
      ...stokes_W_m2.flat(2)].every(Number.isFinite)) throw Error("unresolved image");
  const status=selected_W?"sampled":"dark";
  const diagnostics={radial,azimuth,step_limit_m,focal_undersampling,image_sine:na/(M*glass),
    radial_panels:2*N,azimuth_nodes:2*L,uncollected_nm2:optical.lower_nm2-powers.collected_nm2};
  const result={status,source,optical,x_m,y_m,field_sqrt_W_per_m,stokes_W_m2,irradiance_W_m2,
    ...powers,collected_W,selected_W,diagnostics};
  if (geometry!==undefined) {
    const psf_per_m2=irradiance_W_m2.map(row=>row.map(v=>selected_W?v/selected_W:0));
    const psf={x_m,y_m,psf_per_m2,status,diagnostics:{focal_undersampling}};
    result.detector=detector({...geometry,psf,source,power_W:selected_W});
  }
  return result;
};
