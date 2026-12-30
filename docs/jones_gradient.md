# Transfer across polar gradients / 极向梯度迁移

Start with [the polar-gradient shell](winding_green.md). At each
fixed grid, orientation, wavelength, radius and window, tabulate the
difference between the direct voxel and spherical collocation
endpoints for three slopes g of the index factor 1 + g z/R.

```sh
python benchmarks/jones_odd_voxel.py >odd_voxel.jsonl
python benchmarks/jones_gradient.py >training.jsonl
cat training.jsonl odd_voxel.jsonl | python benchmarks/jones_gradient.py --compare >transfer.jsonl
```

For [the retrospective comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235652607),
subtract a prediction of each endpoint error at g = 0.75.
The constant predictor uses g = 0. The linear predictor uses 0
and 0.5 with weights −0.5 and 1.5. The quadratic predictor uses
−0.5, 0 and 0.5 with weights 0.375, −1.25 and 1.875. Propagate
the target refinement change plus the sum of the absolute weighted
training changes. A reversed endpoint pair is unresolved.

| Method | Joint passes / 72 | Windows with reversed endpoints |
| --- | ---: | ---: |
| Constant | 7 | 46 |
| Linear | 64 | 8 |
| Quadratic | 26 | 34 |

The linear method leaves eight force intervals reversed. The
quadratic method can fare worse because an extremizing phase may
change with g. There is no error guarantee between training points.
These are synthetic diagnostics on already seen targets.

相同网格、方向、几何和相位窗下，用三个极向梯度的端点残差
预测已查看的 g = 0.75。常值、线性、二次分别联合通过 7、64、
26 窗。精度判据沿用原双端限制与参考变化门槛，训练变化按系数
绝对值传播。线性剩余 8 窗轴力端点倒置，保留未决。极值相位
可能切换，提高次数不保证改善。未获连续域误差界。

## Two held gradients / 两个留出梯度

```sh
python benchmarks/jones_gradient.py --held >held.jsonl
cat training.jsonl held.jsonl | python benchmarks/jones_gradient.py --held --compare
```

Use 0 and the training point of the same sign for linear transfer.
The quadratic method uses all three training points. For the
[held cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235713651)
joint counts out of 72 for constant, linear and quadratic transfer
are 4, 64, 24 at −0.75 and 10, 61, 60 at 0.375. At 0.375 the
quadratic method avoids every endpoint reversal but misses twelve
torque windows. The linear method reverses endpoints in eleven
windows. No negative sideband minimum or resolved opposite sign
appears in either set. Geometry and illumination are reused.

留出梯度 −0.75 和 0.375，几何与照明沿用。常值、同向线性和二次
各通过 4、64、24 窗及 10、61、60 窗。0.375 的二次方法虽无端点
倒置，仍有 12 窗转矩超差，线性有 11 窗倒置。两组均未见负侧带
下界或已判定的反号。
