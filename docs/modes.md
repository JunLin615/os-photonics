# Symmetric slab modes and port projection

Run `node tests/modes.cjs` with Node 18 or newer. No dependencies or network
access are needed. This synthetic example uses an infinite slab along y and z.

```js
const modes = require('./os_photonics/modes.cjs');
const slab = {wavelength_nm: 1000, thickness_nm: 500, n_core: 2,
              n_clad: 1.45, polarization: 'TE'};
const x_nm = Array.from({length: 6001}, (_, i) => i - 3000);
const port = modes({...slab, x_nm});
const {E_V_m, H_A_m} = port.modes[0].fields;
const check = modes({...slab, launch: {x_nm, E_V_m, H_A_m}});
console.log(check.modes.map(m => [m.n_eff, m.overlap.forward_W_m]));
```

Expect effective indices about 1.882890 and 1.551356. The first mode
receives approximately 1 W/m. Omit x_nm for dispersion alone.
Repeat with a wider window and finer grid to assess overlap error.

## Conventions

Supply positive vacuum wavelength and full thickness in nm, real
nonmagnetic lossless indices with n_core > n_clad, and TE or TM.
At z = 0 use peak phasors [real, imaginary] with exp(i β z − i ω t).
The core includes |x| ≤ a, where a is half thickness. At its boundaries
the returned field uses the core limit. TE supplies Ey and Hx under
E_V_m and H_A_m, with Hz_A_m longitudinal. TM supplies Ex and Hy,
with Ez_V_m longitudinal. Remaining components vanish. Forward modes
carry 1 W per metre along y through a constant-z plane. The transverse
profile of Ey (TE) or Hy (TM) is positive at x = 0 for even modes and
has positive slope there for odd modes. Preserve that phase when
combining complex amplitudes. The model uses Z0 = 376.730313668 Ω.

For k = 2π / λ, V = ka √(nc² − ns²), set u = V cos θ and w = V sin θ.
Inside, the scalar profile is cos(ux/a) or sin(ux/a). Outside, extend
the boundary value by exp(−w (|x|/a − 1)). Matching the derivative
(TE) or derivative divided by n² (TM) gives

    u − order π/2 = atan2(f sin θ, cos θ)
    f = 1 (TE) or nc²/ns² (TM)
    β² = (k ns)² + (w/a)²

Each order with order π/2 < V has a unique root in (0, π/2).
The solver uses 90 bisections and reports the signed equation residual.
Near cutoff, inspect warnings for roots whose index separation rounds
away. The residual alone does not bound index or material uncertainty.
The squared profile integrates to a (1 ± sin(2u)/(2u)) in the core
and a times the squared boundary value divided by w in both tails
combined. Weight these integrals by n_eff/Z0 for TE or n_eff Z0/n²
for TM and halve for time-averaged power. core_fraction uses this flux.

## Launch and errors

Supply both transverse components in the same basis at the same
wavelength and plane. launch.x_nm must increase and contain an odd
number of points ≥ 3. For real modal components e,h normalized as above
and complex launch components E,H, the forward and backward coefficients
are s ∫(E h ± H e) dx / 4 with s = −1 for TE and +1 for TM.
Backward waves retain transverse E and reverse transverse H. Squared
moduli give positive directional powers in W/m. launch_W_m uses
s Re ∫ E H* dx / 2. unprojected_net_W_m subtracts signed guided power.
It can include radiation, window truncation and quadrature error.
It is neither absorption nor a scattering matrix.

All launch integrals use trapezoids on the supplied window only.
The delta_W_m suffix gives absolute changes when retaining every
other point. This is a sampling diagnostic, not an error bound.
Check sampled_mode_W_m against 1 and refine near the discontinuous
TM electric field. Save the launch arrays with the result.
Limits are 4096 orders and one million combined mode-coordinate
pairs. Asymmetric, absorbing, radiating and anisotropic modes require
a different solver.
