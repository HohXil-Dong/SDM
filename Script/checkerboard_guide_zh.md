# SDM 棋盘试验

两个入口均以 `.inp` 为配置来源：[make_sdm_checkerboard.py](make_sdm_checkerboard.py) 读取其 `slipout` 模型，生成同几何的棋盘模型及配套输入；[run_sdm_checkerboard.py](run_sdm_checkerboard.py) 从棋盘输入读取真值模型和全部数据集，执行 SDM 正演、合成观测和反演。使用 NumPy 与已有 SDM2025 执行文件，不改变科学内核。

## 生成与运行

以下示例从仓库根目录执行，使用当前 `maduo/Inv3/sdm2025_notri.inp`。先保证输入指向已有反演模型，所有依赖可读。当前 Maduo 目录缺少其引用的 `../ZHYRELAX.txt`；需明确准备所用松弛因子表。本次测试在临时副本中采用仓库 `SDM2025/InputFile/sdm2025_example_1/ZHYRELAX.txt`，原目录未修改。

```bash
# 先检查输入和依赖；当前原 Maduo 输入会报缺失松弛表。
python Script/check_sdm_input.py maduo/Inv3/sdm2025_notri.inp --check-only

python Script/make_sdm_checkerboard.py maduo/Inv3/sdm2025_notri.inp \
    -o maduo/Inv3/checkerboard.inp \
    --cell-size 15 9 --high-slip 3 --low-slip 0 --rake 15
python Script/run_sdm_checkerboard.py maduo/Inv3/checkerboard.inp --noise-scale 0 --seed 0

# 要测试独立高斯噪声，另存上次结果后运行：
python Script/run_sdm_checkerboard.py maduo/Inv3/checkerboard.inp --noise-scale 1 --seed 2026

# 真值、恢复及拟合的绘图均读取对应 .inp：
python Script/plot_slip.py maduo/Inv3/checkerboard.inp
python Script/plot_slip.py maduo/Inv3/invwork_checkerboard.inp
python Script/plot_gps_fit.py maduo/Inv3/invwork_checkerboard.inp
python Script/plot_insar_fit.py maduo/Inv3/invwork_checkerboard.inp
```

绘图每次同时保存 PDF 和 600 dpi PNG；地理坐标轴使用十进制度。GPS 图名为 `GPS1_hor/ver` 等，InSAR 图名为观测文件前缀，面板用 `obs/fit/res`。滑动图只对幅值超过全模型最大值 5% 的 patch 画等长方向箭头；该显示阈值不影响模型、棋盘赋值或恢复指标。InSAR 拟合图使用 GMT 原生 `polar` 色带。

生成器的 `-o` 是输出 `.inp`，须与原输入在同一目录，避免改变已有相对路径含义；棋盘模型与输出 `.inp` 同名、扩展名为 `.dat`。不传 `-o` 时使用 `<原输入stem>_checkerboard.inp/.dat`。科学记录保留原几何、约束、数据集、误差、权重、迭代次数、平滑和 `izhy`；校正项设为零，输出文件名改为本次棋盘名称。**生成输入保留正迭代次数，交给运行器使用；不要直接交给 SDM 覆盖棋盘真值。**

| 生成器参数 | 默认值与含义 |
| --- | --- |
| `--cell-size DX DY` | `9 9`，走向/倾向棋盘边长，km |
| `--high-slip`、`--low-slip` | `1`、`0`，m，满足 `0<=low<high` |
| `--rake` | `0`，非零滑动区的共同 rake，度 |
| `--origin X0 Y0` | `0 0`，每段局部原点，km |
| `--phase` | `0`，偶数单元高滑动；`1` 交换高低 |
| `-o` | 配套输出 `.inp`；同时写同名 `.dat` |

运行器只需一个位置参数（棋盘 `.inp`），不再另传模型路径。`--sdm PATH` 默认仓库的 `SDM2025/SourceCode/sdm2025`；`--noise-scale K` 默认 0，`--seed` 默认 0。内核路径在启动时解析，配置内路径在 `.inp` 所在目录解析，SDM 也在该目录运行。

## 棋盘分配与符号

模型遵循原生 SDM 输出：一行表头，空行分段，至少 13 列；额外列保留。各段独立按 patch 中心分箱：

```text
i = floor((x_local_km-X0)/DX)
j = floor((y_local_km-Y0)/DY)
```

`i+j` 偶数取高值（`phase=0`）。边界左闭右开，边缘格可不完整；不移动、分割或重新离散 patch。`x_local` 沿顶边迹线累计，`y_local` 沿下倾，均不是地理经纬度或垂直深度。`idisc=0` 的既有局部坐标同样原样使用。

依据 [sdmoutput.f](../SDM2025/SourceCode/sdmoutput.f)，仅更新走向滑动、下倾滑动、幅值及 rake：

```text
slip_strike   = S*cos(rake)
slip_down_dip = -S*sin(rake)
```

这是上盘相对下盘运动；内核第二分量为上倾，所以输出下倾分量有负号。零幅值 rake 标为 0，滑动保存八位小数，其余文本、行序和分段不变。保留的应力列来自旧模型，必须由后续正演重算。棋盘幅值和 rake 应与输入先验相容；生成器不擅自修改约束。反演仍以等面积或近似等面积子断层为使用前提，不增加变面积网格修正或限制。

## 正反演流程与文件保护

1. 检查模型、数据、松弛表、地球模型/patch 依赖和执行文件。固定方向观测为四列，逐点方向为六列；误差须正且所有数值有限。处理全部 `ngd` 数据集，保持其顺序与文件内行序。
2. 检查测试输出不与原输入、真值、数据和已有预测冲突，再清理本次旧生成文件。将棋盘复制为工作模型。
3. 写正演 `.inp`，设 `niter=0`、`ndpar=0`，运行 SDM。检查退出码、完成标志和全部输出；Fortran `STOP` 可返回零，不能仅检查退出码。逐段核对 patch 数目、几何、行序和真值滑动。
4. 读取正演第 5 列 prediction，仅替换原观测第 3 列，写合成文件；保留表头、坐标、sigma、方向、行序和其余文本。
5. 写反演 `.inp`，恢复原迭代次数及科学设置，仍设 `ndpar=0`。核对恢复模型和预测，计算两个指标 CSV。

以 `checkerboard.inp/.dat` 为例：

| 产物 | 名称 |
| --- | --- |
| 正演/反演输入 | `work_checkerboard.inp`、`invwork_checkerboard.inp` |
| 工作模型/恢复模型 | `work_checkerboard.dat`、`invwork_checkerboard.dat` |
| 正演预测 | 对棋盘 `.inp` 中每个预测 basename 加 `work_` |
| 反演预测 | 对正演预测 basename 再加 `inv` |
| 合成观测 | 对原观测 basename 加 `input_` |
| 控制台记录 | `work_forward.log`、`invwork_inverse.log` |
| 模型/拟合指标 | `invwork_resolution_metrics.csv`、`invwork_dataset_fit.csv` |

SDM 还写 `sXX_<模型名>` 分段文件和 `log_<模型名>` 原生日志。重跑覆盖本次测试产物；比较不同试验需另存结果或使用独立目录。文件名有重复或与原文件冲突即停止，不自动猜测新名字。预测坐标容差为 `5.1e-6°`，模型几何/滑动容差为 `5.1e-5`（对应各列单位），用于容纳原生文本输出精度。

## 校正与噪声

[sdmiterate.f](../SDM2025/SourceCode/sdmiterate.f) 的 `niter=0` 模式将校正参数设为零，不读取已有参数文件；固定非零上下界不能指定正演校正。此流程正反演都移除校正矩阵、参数边界及参数输出记录，保证合成问题一致；原 `.inp` 不变。这是本棋盘试验的选择，**不表示 SDM 不能联合使用 `izhy=1` 和校正项**。另行测试非零校正需显式合成 `C*p_true/datunit`，不属于此运行器。

噪声定义为 `epsilon_i ~ N(0,(K*sigma_i)^2)`，`synthetic_i=prediction_i+epsilon_i`，全部使用原观测单位；sigma 列不变。一个 `numpy.random.default_rng(seed)` 按数据集及测点顺序生成独立噪声；`K=0` 不消耗随机数，直接复制 prediction。此模型不包含空间相关噪声。

## 恢复指标

令 `A_i=length_i*width_i`（km²），`s_i`、`r_i` 为真值/恢复的走向、下倾滑动向量（m），幅值为 `S_i`、`R_i`。`H` 为真值幅值大于零的区域，`L` 为零区域，不另设阈值。

| 字段 | 定义 |
| --- | --- |
| `vector_rmse_m` | `sqrt(Σ A_i*||r_i-s_i||² / Σ A_i)` |
| `relative_vector_error` | `sqrt(Σ A_i*||r_i-s_i||² / Σ A_i*S_i²)` |
| `amplitude_correlation` | 真值/恢复幅值的面积加权 Pearson 相关 |
| `nonzero_amplitude_recovery` | `Σ_H A_i*R_i / Σ_H A_i*S_i` |
| `zero_leakage_rms_m` | `sqrt(Σ_L A_i*R_i² / Σ_L A_i)` |
| `normalized_leakage` | 零区泄漏 RMS / 非零区真值平均幅值 |

模型 CSV 含全断层与分段统计；分母为零或方差为零时 CSV 留空，终端标记 `N/A`。面积加权只是统计方式，不改变反演平滑。

位移残差由合成观测减恢复预测，再乘 `datunit` 转成 m。组内 `q_i=sigma_i^(-2)`，`WRMS_j²=Σ_j q_i*residual_m_i²/Σ_j q_i`；组间 `alpha_j=w_j/Σw_j`，联合 `WRMS²=Σ_j alpha_j*WRMS_j²`。这与 SDM 的组内逆方差归一化、组间权重一致，不直接合并所有点的逆方差。两张 CSV 都记录噪声倍率与种子。

## 当前 Maduo 验证（2026-11-14）

最终模型、拟合结果、CSV、反演日志及必要输入保存在 [结果目录](../maduo/Validation/script_refactor/README.md)。图片已按当前绘图设置重新生成；临时测试文件、正演中间文件和重复旧图已清理。

使用现有双段几何（765＋135＝900 个 patch）及全部 8 个数据集：GPS 行数为 44/44/4/4；InSAR 行数为 2021/1906/1927/2005，总计 7,955。均匀弹性半空间、泊松比 0.25，`datunit=0.01`，平滑记录 `1 0.005 1`，迭代上限 20,000。棋盘为走向 15 km × 倾向 9 km、3/0 m、rake 15°，非零 patch 为 384＋69。未启用校正项。

**函数/数组层面：**新旧输入解析及阶段配置在仓库算例和 Maduo 上一致；棋盘赋值、恢复指标、滑动角点及坐标变换保持相同数值。核对 rake 0/±90/180/270° 的方向与单位箭头；Maduo GPS 自动分组及总拟合/残差正确。临时 U/E/N 乱序夹具验证垂向正负与零值；相同种子噪声可复现，零噪声不改变正演值，sigma/方向/行序保留。InSAR 转换和 DGRN 数值函数与整理前逐元素一致。没有将这些数组检查称为反演验证。

**实际编译运行：**用 GNU Fortran 编译当前 `SourceCode/*.f`，参数 `-O2 -fcheck=all -ffpe-trap=invalid,zero,overflow`，在临时 Maduo 副本运行完整正反演。无噪声、seed=0，SDM 报告 742 次成功迭代收敛，模型/预测有限且校正为零；原观测、输入、模型、预测及已有图片的哈希未改变。此轮只使用上述仓库松弛表，不能假定它与原 Maduo 反演曾用的缺失表相同。

| 全断层结果 | 数值 |
| --- | ---: |
| 滑动向量 RMSE | 1.582592 m |
| 相对向量误差 | 0.743686 |
| 幅值相关系数 | 0.169518 |
| 非零区幅值恢复率 | 0.555532 |
| 零区泄漏 RMS | 1.581415 m |
| 联合位移 WRMS | 0.0242799 m |

流程成功不等于棋盘恢复良好；这里相关系数低、零区泄漏明显，应结合恢复图判断。此轮已实际执行 GMT/Matplotlib 绘图及所给 RGB CPT 读取；未重跑原真实地震联合校正反演、带噪声的完整反演、分层/3D Green's functions 或 Windows，也未重新执行此前的 zhy 专用矩阵诊断。没有保留大型测试框架或过时测试入口。
