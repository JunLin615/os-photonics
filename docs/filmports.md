# Coherent illumination at both ports / 双侧相干激励

```python
from os_photonics import solve
case = solve({"task":"examples"})["filmports"]
for sign in (1, -1):
    case["incident"] = [[1, 0], [sign, 0]]
    print(solve(case)["result"]["layer_W_m"])
```

Use the [film](film.md) conventions and two transparent propagating exterior media. Each complex input amplitude is in √(W/m) for the same illuminated strip per unit invariant width. Port order is front, rear. The phase references are z=0 and the final interface. The global tangential axes stay fixed. The rear incident wave has the same kx and opposite sign of kz. The supplied angle_deg is the front angle. The rear angle follows conservation of tangential momentum.

The returned power-normalized S maps incoming to outgoing amplitudes and can be passed to [ports](ports.md) with a source label. Match the physical media, transverse momentum and reference planes when joining sections. The solver superposes both solutions inside each layer before integrating [electric dissipation](film.md). The example changes absorption from about 0.71487 to 0.00376 W/m by changing only relative phase. The total input stays at 2 W/m. Average powers over independent phases for mutually incoherent inputs. The method excludes partial spatial overlap and beams of different tangential momenta.

从前后两个参考面输入复振幅，模平方单位为 W/m。切向电场坐标固定，前后波切向动量相同，法向方向相反。先叠加层内复场再积分电场耗散。合成例中两束光总输入保持 2 W/m，仅切换相对相位便显著改变膜层吸收。模型要求两侧端口透明且可传播，未考虑光斑错位。

For vacuum on both sides, [joint heat and force](film_loads.md) accepts partial coherence.
两侧真空时可按部分相干度同时求[点热源与力](film_loads.md)。
