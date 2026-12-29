# Mirror phase and receiver projections / 镜面相位与接收投影

Synthetic ordinary lab optics. Use Python ≥3.10, NumPy, SciPy and Node
≥18. With local source trees at the pins below, install into a fresh
environment. Run from outside the trees. The last argument supplies the
read-only synthetic Physics model. Execution needs no online service.

    python -m pip install /path/to/optics-pin /path/to/physics-pin
    python /path/to/this/benchmarks/mirror_port.py /path/to/physics-pin

* [Photonics abfc508](https://github.com/JunLin615/os-photonics/tree/abfc508a44f4cb2ead56520956ccb251f4ed1641)
* [Physics 186e3d8](https://github.com/JunLin615/os-physics/blob/186e3d8f2e655837afd3ba85c08541799458bbd3/benchmarks/mirror_beam.py)
* [Installed run](https://github.com/JunLin615/os-photonics/actions/runs/52590415864)

## Three independent controls / 三组独立对照

1. At 633 nm in air with exp(−iωt), positive sag z **away** from the source
   changes reflected path by 2z. A matched Gaussian has intensity
   exp(−2r²/w²). For z=b(2r²/w²−1), b=25.1863 nm, set a=4πb/λ.
   Substituting u=2r²/w² gives ∫ exp(−u+ia(u−1))du from zero to infinity,
   or exp(−ia)/(1−ia). Radial quadrature to 5w gives 0.89383605−0.03250751i
   and power 0.79999962. Missing the double pass gives 0.94117634.
   Opposite points have opposite slopes so the weighted mean slope is zero,
   as for a piston. A pure phase leaves incident power unchanged. Piston
   multiplies the amplitude by a unit phasor. Bow reversal conjugates it.
2. Separately prescribe peak Eₓ=exp(−r²/w²+iφ) V/m and Hᵧ=Eₓ/Z₀ at a
   fiber plane, w=2050 nm, radius 1700 nm, indices 1.45/1.444.
   The [HE11 projection](fiberport.md) integrates both transverse fields
   to 6w with eight azimuths and 16 then 32 radial nodes on each side
   of the core boundary. The x amplitude relative to flat is
   0.89490739−0.05645464i. Forward power relative to flat changes from
   0.804046346 to 0.804046363 upon refinement. This trace omits any
   propagation between planes, self-consistent facet scattering and
   wavefront-induced changes to the impedance.
3. Read bench-frame x,y in m from full.points_m at z=2 mm and index
   fields.structure.displacement_m by full.nodes. The outward normal
   points +z toward the source, hence OPD=−2u_z. Preserve piston against
   the undeformed face. For this free plate a through-thickness thermal
   gradient gives OPD minus center = 0.005 m⁻¹ times squared distance
   from center. Quadratic interpolation uses nine vertices on the 10 mm
   square and checks the other 16 points of a second 5×5 grid. Maximum
   difference 1.68e−19 m here reflects polynomial reproduction only.
   A centered w=4 mm beam has 0.975316 of its power inside the face.
   For a matched receiver truncated to that face, power relative to
   the flat clipped case is 0.900700. Changing Gauss order 16→32 shifts
   amplitude by 3.4e−15. No extrapolation or recovery from RMS or slope.

三组均为公开合成对照。标量高斯用 1/e² 强度半径，反射双程光程差。
零平均斜率仍可有明显的模式损失。给定切向电磁场后，HE11 正向投影
相对平面波前的功率比为 0.804046，不能当作端面耦合效率。第三组只用
Physics 已求出的带符号节点位移，正法向指向光源，光程差为 −2u_z。
保留相对初始镜面的活塞项。网格留出检验针对二次自由热弯曲，无法
外推到一般支撑、非均匀加热或未覆盖口径。未使用实测数据。
