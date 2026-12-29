'use strict'
const solve=require('../os_photonics/beam.cjs')
const q={"source":"synthetic beam","spectrum":{"kind":"synthetic","source":"synthetic vendor","passive_bounds":true,"rows":[{"wavelength_nm":532,"angle_deg":45,"polarization":"unpolarized","T":0.1,"abs_error_T":0.01}]},"rays":[{"polarization":"s","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":3},{"polarization":"p","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":1}]}
const check=v=>{if(!v) throw Error('Inconsistent passive bounds')}
const close=(a,b)=>check(a.every((v,i)=>Math.abs(v-b[i])<1e-10))
const run=()=>solve(q).bands.pump
close(run().transmission_bounds,[.045,.165])
const row=q.spectrum.rows[0]
q.rays.push({...q.rays[1],power_W:2})
close(run().transmission_bounds,[.09,.11])
q.rays.pop()
// Independent enumeration in tenths. All constraints and all
// vertices in this example lie on that grid.
Object.assign(row,{T:.35,abs_error_T:.05,R:.5,abs_error_R:.1})
q.spectrum.rows.push({...row,polarization:'s',R:.65,abs_error_R:.05,T:.25,abs_error_T:.15})
q.spectrum.rows.push({...row,polarization:'p',R:.4,abs_error_R:.2,T:.25,abs_error_T:.25})
const T=[],R=[]
for(let a=6;a<=7;a++)for(let b=2;b<=6;b++)
  for(let c=1;c<=4;c++)for(let d=0;d<=5;d++)
    if(a+c<=10&&b+d<=10&&a+b>=8&&a+b<=12&&c+d>=6&&c+d<=8){
      T.push((3*c+d)/10)
      R.push((3*a+b)/10)
    }
close(run().reflected_W,[Math.min(...R),Math.max(...R)])
close(run().transmitted_W,[Math.min(...T),Math.max(...T)])
q.rays.push({...q.rays[0],angle_deg:44})
check(run().uncovered_W===3)
row.T=.95
let rejected=false
try{run()}catch(e){rejected=e instanceof RangeError}
check(rejected)
