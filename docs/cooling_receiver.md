# Mean rise after switch-off / 关断后平均温升

Install NumPy and OS Photonics. Run without a checkout or Node.

```sh
python -m os_photonics --python-example cooling_receiver | python -m os_photonics.cooling_receiver
```

A homogeneous cube [0,L]³ has a fixed bath at z=0 and zero normal
flux elsewhere. Heat uniformly in each source box until steady state,
then switch all sources off at t=0. Supply a nonempty source description,
length_m (L), conductivity_W_mK, capacity_J_m3K (volumetric), sources_m
and receivers_m (lists of boxes, each with three [low, high] intervals
in x,y,z in metres). Each power_W entry is watts integrated over a
source. Overlaps add. This models prescribed heat. Optical absorption
and heat conversion must be determined separately.

Each gate uses positive time_s since switch-off and nonnegative duration_s
in seconds. Read response_K as mean rise above the bath, averaged over
the receiver volume and time interval. Gate and receiver order follow
the input. Zero duration returns an instant. order gives the positive
number of terms per axis. Check tail_K against your budget even for
status computed. Too small an order may give a negative estimate.

Optional clock_radius r in (0,1) allows each start to be scaled by
1+δ for |δ|≤r, at fixed duration. Add δ times clock_slope_K to response_K.
Bound the residual by clock_tail_K plus δ² times clock_quadratic_K.
These bounds exclude floating-point and physical uncertainties. A shared
clock uses a single δ across readings. This interface does not infer it.

Python callers can pass the same arguments to solve or use response
for K/W matrices with one gate's time_s, duration_s and geometry.
For each thermal decay rate λ, integrate a rectangular exposure of
duration d by multiplying the start term by −expm1(−λd)/(λd).
This factor lies between 0 and 1 so the start-time tail still applies.
See [series and sign checks](winding_green.md) and
`python examples/heat_exposure.py < inscribed.jsonl` in the checkout.

合成算例用均匀立方介质，底面恒温、其余绝热。给出每个长方体的
积分热功率，达稳态后一同瞬时关断。每次读出按接收区体积与时间窗
平均，单位 K，表示相对热浴的温升。时间偏差只改变起点，不改变
曝光宽度。按输入顺序读取每次曝光与每区读数，并检查尾界。浮点、
材料误差和真实快门响应未包括。

The base package can list this utility without NumPy. Its CLI and
solve return status missing_dependency, package numpy and no gate
results when NumPy is absent. Only computed includes temperature data.

基础安装缺少 NumPy 时返回 missing_dependency 和空读数，不表示已完成
计算。安装 NumPy 后重新运行同一输入。
