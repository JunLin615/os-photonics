'use strict';
const fiberbeat=require('../os_photonics/fiberbeat.cjs');
const fiberhe=require('../os_photonics/fiberhe.cjs');
const fiberhigher=require('../os_photonics/fiberhigher.cjs');
const fiberport=require('../os_photonics/fiberport.cjs');
const check=ok=>{if (!ok) throw Error('unexpected fiber beat result');};
const near=(x,y,t=1e-8)=>{if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y);};
const guide={wavelength_nm:1550,radius_nm:500,n_core:1.8,n_clad:1};
const p={...guide,source:'synthetic',forward:{HE11_x:[1,0],TM01:[1,0]},lengths_nm:[0,1000],
  sector:{radius_nm:500,center_rad:0,span_rad:Math.PI}};
const r=fiberbeat(p),L=r.pairs[2].beat_length_nm;
const [,tm]=fiberhigher(guide).modes;
const he=fiberhe(guide);
near(L,1550/(he.n_eff-tm.n_eff));
check(r.pairs[0].status==='degenerate'&&r.pairs[0].beat_length_nm===null);
const mean=(he.core_power_fraction+tm.core_power_fraction)/2;
const test=fiberbeat({...p,lengths_nm:[L/2,L,L*1.25],half_range_nm:L/2});
for (const s of test.samples) near(s.mean_sector_net_W,mean);
near(test.samples[0].sector_net_W+r.samples[0].sector_net_W,2*mean);
near(test.samples[1].sector_net_W,r.samples[0].sector_net_W);
near(test.samples[2].sector_net_W,mean);
check(r.samples[0].sector_net_W>mean+0.3);
const full=fiberbeat({...p,sector:{...p.sector,span_rad:2*Math.PI}});
for (const s of full.samples) near(s.sector_net_W,2*mean);
const large=fiberbeat({...p,sector:{...p.sector,radius_nm:8000,span_rad:2*Math.PI}});
for (const s of large.samples) near(s.sector_net_W,2,1e-7);

// Independent real-space reconstruction of all four modes and
// projection with tensor Simpson quadrature, without Fourier weights.
const points_nm=[],weights=[];
const sector={radius_nm:480,center_rad:0.7,span_rad:2.5};
const sw=(i,N)=>i===0||i===N?1:i%2?4:2;
for (let i=1;i<=32;i++) for (let j=0;j<=48;j++) {
  const r=sector.radius_nm*i/32,phi=sector.center_rad+sector.span_rad*(j/48-0.5);
  points_nm.push([r*Math.cos(phi),r*Math.sin(phi)]);
  weights.push(sw(i,32)*sw(j,48)*r*sector.radius_nm*sector.span_rad/(32*48*9));
}
const basis=[0,Math.PI/2].map(polarization_rad=>fiberhe({...guide,points_nm,polarization_rad}));
basis.push(...fiberhigher({...guide,points_nm}).modes);
const forward={HE11_x:[1,0],HE11_y:[0.1,0.4],TE01:[0,-0.5],TM01:[0.6,0.2]};
const a=Object.values(forward),z=723;
const samples=points_nm.map((point_nm,i)=>{
  function field(key) {
    return [0,1].map(k=>{
      let re=0,im=0;
      basis.forEach((m,j)=>{
        const t=2*Math.PI*m.n_eff*z/1550,v=m.fields[i][key][k][0];
        re+=v*(a[j][0]*Math.cos(t)-a[j][1]*Math.sin(t));
        im+=v*(a[j][0]*Math.sin(t)+a[j][1]*Math.cos(t));
      });
      return [re,im];
    });
  }
  return {point_nm,weight_nm2:weights[i],E_V_m:field('E_V_m'),H_A_m:field('H_A_m')};
});
const port=fiberport({...guide,samples,source:p.source,include_higher:true});
const f=fiberbeat({...p,sector,forward,lengths_nm:[z]});
near(f.samples[0].sector_net_W,port.input_net_W,3e-6);
for (const name of ['forward','backward']) for (let j=0;j<4;j++) for (let k=0;k<2;k++)
  near(f.samples[0]['window_'+name][j][k],port[name][j][k],3e-6);
const imported=fiberbeat({port,sector,lengths_nm:[0]});
near(imported.omitted.unassigned_net_W,port.unassigned_net_W);
near(imported.forward_W,port.forward_W);
check(imported.omitted.backward_W>0);
near(imported.samples[0].forward[3][1],port.forward[3][1]);
let rejected=false;
try {fiberbeat({port:{...port,wavelength_nm:1540},sector,lengths_nm:[0]});} catch {rejected=true;}
check(rejected);
const single=fiberbeat({...p,radius_nm:350,forward:{HE11_y:[0,1]}});
check(single.single_mode && single.mode_names.length===2);
near(single.samples[0].sector_net_W,single.samples[1].sector_net_W);

// Average all beat terms over a finite length interval independently.
const d=500,N=128;
const scan=fiberbeat({...p,sector,forward,lengths_nm:Array.from({length:N+1},(_,i)=>z-d+2*d*i/N)});
const direct=scan.samples.reduce((sum,s,i)=>sum+s.sector_net_W*sw(i,N),0)/(3*N);
const avg=fiberbeat({...p,sector,forward,lengths_nm:[z],half_range_nm:d});
near(avg.samples[0].mean_sector_net_W,direct);
for (const bad of [{radius_nm:350},{backward:{}},{half_range_nm:1},{port},{sector:{...sector,span_rad:7}},
    {forward:{TE11:[1,0]}},{forward:{TM01:[0,0]}},{source:''}]) {
  let failed=false;
  try {fiberbeat({...p,...bad});} catch {failed=true;}
  check(failed);
}
