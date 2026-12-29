const run = require("../os_photonics/cli.cjs");
const req = JSON.parse(run('{"task":"examples"}')).wavefront;
const solve = req=>JSON.parse(run(JSON.stringify(req))).result;
function near(a,b,tol=1e-13) {
  if (!(Math.abs(a-b)<tol)) throw Error(a+" differs from "+b);
}
const saddle = solve(req);
near(saddle.plane_removed.relative_axial_intensity,0);
near(saddle.plane_removed.rms_m,125e-9);
near(solve({...req,angle_deg:60}).plane_removed.relative_axial_intensity,0.5);
const plane = solve({...req,area_m2:[1e-6,2e-6,2e-6,4e-6],
  displacement_m:req.points_m.map(([x,y])=>[1e-9,0,1e-7+1e-4*x+2e-4*y])});
near(plane.gradient[0],2e-4);
near(plane.gradient[1],4e-4);
near(plane.plane_removed.rms_m,0,1e-20);
near(plane.plane_removed.relative_axial_intensity,1);
