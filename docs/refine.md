# Thickness refinement / 膜厚细化

Use the [design](design.md) targets, allowed_materials and scenarios
with one stack. Only transparent propagating stacks and R or T are
supported. Each layer varies independently. The compiled reflection
recursion differentiates (r+z)/(1+rz) with respect to its complex
round-trip return z. A reverse pass accumulates all dR/dd in linear
time. Use T = 1−R. The ordinary film solver checks the objective at
the initial and returned thicknesses.

For weighted margins m the line search improves
−τ log Σ exp(−m/τ), τ = smoothing. Worst-case targets contribute
individual terms, mean targets one term per scenario. The reported
solution has the best actual minimum margin visited. Repeated worst
samples can affect the smoothed trajectory. Start with feasible
thickness bounds in nm for every scenario. step_nm limits the largest
component of each step. max_evaluations includes the initial state.
Neither stalling nor budget exhaustion establishes optimality.

Optional quantum_nm gives a second candidate rounded to a common
zero-based tick grid and constrained by every scenario. Inspect
quantized.training separately. The nearest ticks need not maximize
the margin or even pass. Holdout targets never enter search.

```sh
python examples/recipe_challenge.py
python examples/detector_redesign.py
```

合成二向色镜在短波偏重的探测条件下，16 层原方案低于 70% 目标。
另一轮搜索从 32 层、490 nm 中心参数出发，使用相同 H/L 色散表，
每层 50–110 nm，厚度步距 0.25 nm，独立调整各层。训练时对 532 nm
取 40°、45°、50° 下两偏振的最大泄漏，对信号取 45° 下每 10 nm 的
等入射偏振探测权重，另查 ±1% 共同沉积偏差。首层 50.50 nm 在薄档
会低于 50 nm，量化应至少取 50.75 nm。返回候选须重新评估。

脚本对量化结果用连续角度和共同厚度范围复核激发光，再用分段积分核对
三档厚度下的 550–900 nm 探测率。增加膜层数改变了设计空间，不能据此
断言 16 层无解。未验证信号的连续膜厚包络、入射角扩展、独立随机层差、
背面反射、吸收、机械应力或实际工艺。全部为合成算例。
