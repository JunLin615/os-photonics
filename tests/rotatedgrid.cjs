"use strict"
const run=require("../os_photonics/volumegrid.cjs")
const req={"task":"volumegrid","optical":{"task":"voxelheat","source":"synthetic","device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"n":[1.8,0.02]}]},"irradiance_W_m2":1000000,"origin_m":[0,0,0],"axes_bench":[[0.7071067811865476,0.7071067811865476,0],[-0.7071067811865476,0.7071067811865476,0],[0,0,1]]},"rotate":true,"weights":true,"grid":{"frame":"bench","origin_m":[-2e-8,-2e-8,-2e-8],"spacing_m":[4e-8,4e-8,4e-8],"shape":[1,1,1]}}
function near(a,b){if(!(Math.abs(a-b)<1e-11))throw Error(a+" != "+b)}
const clipped=run(req)
near(clipped.mapped_W/clipped.total_W,2*(Math.SQRT2-1))
if(clipped.grid!==null||clipped.status!=="incomplete")throw Error("missing corners")
const a=Math.SQRT1_2,b=1/Math.sqrt(6),c=1/Math.sqrt(3)
req.optical.axes_bench=[[a,b,c],[-a,b,c],[0,-2*b,c]]
const L=40e-9
// z is proportional to the sum of three independent uniform variables.
// Cut at 1/3 and 2/3 of the projected span: two corner tetrahedra.
req.grid={frame:"bench",origin_m:[-L,-L,-1.5*c*L],spacing_m:[2*L,2*L,c*L],shape:[1,1,3]}
const r=run(req)
if(r.status!=="mapped")throw Error("coverage")
for(const [i,f] of r.transfer[0])near(f,[1/6,2/3,1/6][i])
near(r.mapped_W/r.total_W,1)
for(const x of r.shift_m)near(x/L,0)
// Split an oblique solid into disjoint bricks. Complementary bricks
// related by central inversion receive exactly equal power.
for(const n of [3,4,7]){
  const grid={frame:"bench",origin_m:[-L,-L,-L],spacing_m:Array(3).fill(2*L/n),shape:[n,n,n]}
  const u=run({...req,grid})
  near(u.mapped_W/u.total_W,1)
  const values=u.grid.generation_W_m3
  values.forEach((x,i)=>near((x-values.at(-i-1))*L**3/u.total_W,0))
}

// The right half of the diamond has a triangular cross section.
const half={frame:"bench",origin_m:[0,-L,-L/2],spacing_m:[L,2*L,L],shape:[1,1,1]}
for(const [axes,x] of [[[[1,0,0],[0,1,0],[0,0,1]],.25],
  [[[a,a,0],[-a,a,0],[0,0,1]],a/3]]){
  const optical={...req.optical,axes_bench:axes}
  const m=run({...req,optical,grid:half})
  near(m.mapped_W/m.total_W,.5)
  near(m.covered_centroid_m[0]/L,x)
  near(m.clipping_shift_m[0]/L,x)
  near(m.cell_shift_m[0]/L,.5-x)
  near(m.shift_m[0]/L,.5)
  const empty=run({...req,optical,grid:{...half,origin_m:[L,L,L]}})
  if(empty.grid||empty.cell_shift_m||empty.clipping_shift_m||empty.covered_centroid_m)
    throw Error("empty intersection has no centroid")
}
// The lower 1/3 of the diagonal span is a tetrahedron.
// Its mean height is 3/4 of its altitude above the low vertex.
const corner=run({...req,grid:{...req.grid,shape:[1,1,1]}})
near(corner.clipping_shift_m[2]/L,-.75*c)
near(corner.cell_shift_m[2]/L,-.25*c)
