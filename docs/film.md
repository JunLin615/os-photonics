# Coherent isotropic films

Use vacuum nm, exp(−iωt), +z into the stack, incidence in xz, signed angle from the normal in degrees. Supply passive nonmagnetic indices as numbers, [n,k] for n+ik, or {"source":"synthetic","samples":[[500,2,0],[600,2.1,0]]} with linear n,k interpolation and no extrapolation. incident_n defaults to 1 and must be real. Order layers from incidence to the semi-infinite substrate_n. For a coherent back surface include the substrate as a layer and specify the exit medium as substrate_n.

Complex pairs are real and imaginary parts. r,t reference tangential electric field at the first and last interface, fixed +y for s and +x for p even on reflection. Phases in radians are wrapped and null below amplitude 1e-14. Layer fields use the same unit incident amplitude and q = kz/k0. R,T and individual layer A use normal Poynting flux relative to incident flux. T enters the substrate, including any future substrate absorption. A sums finite layers only. balance_error is 1−R−T−A, a consistency check, not an accuracy estimate. Exact longitudinal cutoff is unsupported. Check sensitivity to optical constants, thickness and phase resolution before interpreting fine fringes.
膜系按入射顺序排列，真空波长及厚度单位为 nm，复数为实部、虚部对。相位以首末界面的切向电场为准，采用 exp(−iωt)，光沿 +z 入射。膜层吸收通过层内耗散积分计算，以法向入射能流归一，进入半无限基底的功率不计入膜层热源。

### Complex transmission derivative / 透射导数

Set transmission_sensitivity=true for dlogt_per_nm, one complex pair
per layer in incident order. Where t is resolved, multiply by t to
obtain ∂t/∂d at fixed indices, wavelength and incidence. The real
part is the local slope of log magnitude, the imaginary part the
phase slope in rad/nm. At vanishing numerical transmission the returned
factor is a formal propagation derivative. It does not recover a
measurable phase.

At each interface let r be the bare reflection coefficient, b the
round-trip return from the next layer, D=1+r b and U the derivative
of the preceding log transmission terms with respect to the current
effective reflection. Start U=0. The derivative with respect to b
is C=U(1−r²)/D²−r/D. For the next layer with one-way propagation p
and normal wavenumber β in rad/nm, record iβ(1+2 C b), then pass
U=C p² to the next interface. No phase unwrapping is needed.

### Weak absorption and field nodes / 微弱吸收和驻波节点

The layer absorptance is the integrated electric dissipation divided by
incident normal flux. Let L be the forward tangential electric amplitude
at the left face, B the backward amplitude at the right face and
u+i v = k₀ q d. The depth average of the squared tangential field is

    F (|L|² + |B|²) + 2 C Re(L conj(B))
    F = (1 − exp(−2v))/(2v), C = exp(−v) sinc(u)

with sinc(u) = sin(u)/u and continuous limits at zero. For p add the
same expression with B negated and multiplied overall by |kx/kz|²
for the normal component. Multiply the sum by k₀ d Im(n²) and divide
by the incident admittance. In [filmports](filmports.md) combine both
inputs before applying the integral to the power-normalized fields.

Compute the form as (F−|C|)(|L|²+|B|²) + |C| |L+sign(C)B|².
For small u,v use the even series for exp(−v)(sinh(v)/v−sin(u)/u).
This avoids cancellation in thin layers at an electric-field node.
A zero extinction coefficient returns zero layer heating directly.
Balance against the outgoing flux remains a separate numerical check.

For a synthetic vacuum-matched layer with d = λ = 600 nm and extinction
coefficient 1e−18, normal-incidence A ≈ 4π×10⁻¹⁸. Subtracting the
face fluxes can return zero. This arithmetic test says nothing about
whether optical constants or measurements resolve that loss.

微弱吸收可远小于两端能流相减的舍入误差。按正向波左端和反向波右端的复振幅
积分耗散，p 偏振额外计入纵向电场。在薄层驻波节点附近用级数计算小差值。
保留总能量残差作为独立检查。极小消光系数只用于合成数值对照。
