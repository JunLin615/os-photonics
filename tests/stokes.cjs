const run = require("../os_photonics/cli.cjs");
const solve = req => JSON.parse(run(JSON.stringify(req))).result;
const base = {task:"stokes",wavelength_nm:600,angle_deg:0,substrate_n:1};
function near(x,y) {
  if (!(Math.abs(x-y)<1e-11)) throw Error(x+" differs from "+y);
}
const s = [2,0.3,-0.4,1.2];
const empty = solve({...base,stokes_W:s});
s.forEach((x,i)=>near(empty.transmitted_W[i],x));
const hwp = solve({...base,stokes_W:s,
  layers:[{axis:[1,1,0],n_o:1,n_e:2,thickness_nm:300}]});
[2,-0.3,-0.4,-1.2].forEach((x,i)=>near(hwp.transmitted_W[i],x));
const brew = solve({...base,angle_deg:Math.atan(1.5)*180/Math.PI,substrate_n:1.5,
                    stokes_W:[1,0,0,0]});
near(brew.reflected_W[0],0.5*(1.25/3.25)**2);
near(brew.reflected_W[1],-brew.reflected_W[0]);
near(brew.unaccounted_W,0);
const tir = solve({...base,incident_n:1.5,angle_deg:60,stokes_W:s});
near(tir.transmitted_W[0],0);
near(tir.reflected_W[0],2);
