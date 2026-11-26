# SDM 科研脚本

脚本负责输入准备、棋盘试验和绘图；科学内核仍为 `SDM2025/SourceCode`。入口统一采用 `snake_case.py`：`check_*` 检查输入，`make_*` 生成输入，`run_*` 执行试验，`plot_*` 绘图。Python 需要 NumPy；绘图需要 Matplotlib，GPS/InSAR 地图还需要 GMT 6；棋盘运行器需要编译好的 SDM2025。

## 入口与数据流

| 入口 | 输入 → 输出 |
| --- | --- |
| `check_sdm_input.py` | `.inp` → 基础检查；输出项不匹配时原地补全 |
| `insar_to_sdm.py` | 方向余弦观测 → 六列 SDM 观测 |
| `make_sdm_corrections.py` | `.inp` 和校正模式 → 完整校正矩阵 |
| `make_dgrn_model.py` | CRUST1.0/USTC2.0 和坐标 → DGRN 模型段及速度图 |
| `make_sdm_checkerboard.py` | `.inp` 指定的模型 → 棋盘模型及配套 `.inp` |
| `run_sdm_checkerboard.py` | 棋盘 `.inp` → 正演、合成观测、反演、指标 CSV |
| `plot_slip.py` | `.inp` 指定的模型 → 3D 图、带等长箭头的分段图、角点和迹线 |
| `plot_gps_fit.py` | `.inp` 指定的 GPS 拟合结果 → 各组水平/垂向图及合并表 |
| `plot_insar_fit.py` | `.inp` 指定的一维拟合结果 → 各数据集的观测/拟合/残差图 |

`make_offset_euler.py` 和 `make_sdm_ramp.py` 是校正矩阵辅助模块；`sdm_input.py` 共用输入记录读取，`sdm_plot.py` 共用拟合读取和 GMT 调用。辅助模块无命令行。原 `plot_gps_fit.sh`、`plot_insar_fit.sh` 已由同名 `.py` 取代，不保留旧参数接口；zhy 专用测试入口已清理。

以下命令从仓库根目录执行。`.inp` 内的路径均相对于 **该 `.inp` 的目录**；命令行中的 `-o` 和 `--cpt` 相对于启动目录。校正生成器另有 `--workdir`，原有接口保持不变。绘图不依赖松弛文件或校正矩阵，但需要原观测、模型及本次拟合输出；不重新执行反演。

## 检查与补全输入

```bash
# 只检查，不写文件；发现错误或输出项不匹配时返回非零退出码。
python Script/check_sdm_input.py case.inp --check-only
# 基础检查通过后，原地补全数量不匹配或格式损坏的输出段。
python Script/check_sdm_input.py case.inp
```

检查按当前 `sdmgetinp.f` 的记录顺序进行：EARTHMODEL 类型、泊松比或外部格林函数文件；断层记录、rake 边界、深度、尺寸和倾角；观测文件、四列/六列格式、方向和正误差；校正参数边界及一行表头后的 `nobs × ndpar` 矩阵；迭代和平滑记录。`iearth=1` 检查八个实际使用的 `.ss/.ds/.cl` 文件，不要求源码跳过的切向 `.cl`；`iearth=2` 检查两个矩阵文件是否存在，不读取其数值内容。正迭代次数要求松弛表存在；`niter=0` 要求输入指定的滑动模型存在。遇到上述错误即停止，不写回。

输出应为一个模型名，随后按数据集顺序列出 `ngd` 个预测文件名，`ndpar>0` 时再接一个参数文件名。数量和格式正确时保留所有原命名；不匹配时统一重建为 `slip_model.dat`、各观测文件的完整 basename 追加 `.txt`，以及有校正项时的 `para.dat`。例如 `GPS/coseis.ns1` 对应 `coseis.ns1.txt`，`InSAR/los.dat` 对应 `los.dat.txt`。仅替换输出记录，保留其他记录和注释；默认文件名重复或会覆盖输入数据时报告错误。

这是基础格式检查，不评估格林函数内容、矩阵秩、反演收敛或等面积条件；也不能从数量正确的输出名推断用户是否排错了数据集。保留源码允许的自动走向估计和 patch 中心参考点设置，不增加网格限制。

## 自动绘图

```bash
python Script/plot_slip.py maduo/Inv3/sdm2025_notri.inp
python Script/plot_gps_fit.py maduo/Inv3/sdm2025_notri.inp
python Script/plot_insar_fit.py maduo/Inv3/sdm2025_notri.inp

# CPT 为显式路径，不硬编码个人目录。
python Script/plot_slip.py maduo/Inv3/sdm2025_notri.inp -o figures/maduo_slip \
    --cpt /home/rendong/Src/FFI/script/plot/cpt/slip_white_rainbow.cpt --vmax 7
python Script/plot_insar_fit.py maduo/Inv3/sdm2025_notri.inp -o figures \
    --data-range=-150/150/10 --residual-range=-150/150/5

# 可显式选数据集，并复用原 Maduo 地图范围、箭头比例。
python Script/plot_gps_fit.py maduo/Inv3/sdm2025_notri.inp -o figures \
    -g 1,2 -g 3,4 --region 97.2/99.8/33.8/35.4 --scale 0.02 --reference 50
python Script/plot_insar_fit.py maduo/Inv3/sdm2025_notri.inp -i 5,6,7,8 \
    --region 97/100/33.8/35.4
```

GPS 自动将固定方向为正 N/E/U、原观测站点坐标和行序完全一致的文件分组；方向由 incidence/azimuth 决定。N/E 必须成对，U 可独立或附加。若两组站点坐标完全相同且分量重复，会要求用 `-g` 指定分组；不猜文件名前缀，不重排站点。显式 `-g` 只绘制指定组。校正生成器仍要求显式分组，允许不同分量缺测或乱序；这与绘制同站水平矢量的要求不同。

两者都不要求 `.inp` 中的 GPS 数据集按 N/E/U 固定顺序排列；例如 E、InSAR、U、N 也可显式分组。绘图要求的是同组分量**文件内部的测站行序一致**。预测文件列表和校正矩阵的观测行始终须对应 `.inp` 的数据集顺序。

InSAR 默认选逐点方向或非 NEU 轴向的固定方向数据集；`-i` 可覆盖选择，包括方向恰与 NEU 重合的 SAR。`.inp` 没有传感器类型标签，角度识别只是默认规则。地图默认范围为所绘数据和断层投影的包围框，加 8% 边距（每侧至少 0.02°），可用 `--region` 固定。

GPS 默认将组内最大观测/拟合矢量画为 1.5 cm；`--scale` 为 cm/输入位移单位，`--reference` 为输入单位，默认参考箭头长 1 cm。自动比例按组计算，跨组比较请显式指定相同比例。U 正值向上，负值向下，零值不画箭头；拟合输出无误差列，不画误差椭圆。

InSAR 固定使用 GMT 原生 `polar` 色带，不接受 `--cpt`。每图的观测/拟合共用对称色限，残差使用自身的对称色限；默认各数据集独立计算并打印。跨图比较请指定相同 `--data-range`、`--residual-range`（`min/max[/step]`，负数建议用等号形式）。范围只含 `min/max` 时保留色带分段，额外指定 step 则由 GMT 按该步长重采样。

滑动平面图横轴沿走向、纵轴向下倾，两轴等比例。箭头表示上盘相对下盘运动，在该坐标中为 `(cos(rake), -sin(rake))`：0° 向右、90° 向上倾、−90° 向下倾、180° 向左。只在幅值**严格大于全模型最大滑动量的 5%** 时画箭头，阈值不受 `--vmax` 影响；所有段的箭头长度固定为全模型最小 patch 边长的 0.65 倍，长度不编码滑动量。3D 几何与原有球面局部近似不变。颜色默认 `viridis`，可用 `--cmap`；`--cpt` 支持所给 FFI 目录的 RGB 四字段 `z r/g/b z r/g/b` 格式，将 CPT 数值域缩放到 `0..vmax`，保留色带不连续和非均匀间隔。`--vmax` 默认全模型最大滑动（m）。

| 工具 | 默认输出（`.inp` 所在目录） | `-o` 含义 |
| --- | --- | --- |
| Slip | `<模型名>_3d.pdf/.png`、`<模型名>_s01.pdf/.png` 等、`_patches.dat`、`_trace.gmt` | 无图片扩展名的路径前缀 |
| GPS | `GPS1_hor.pdf/.png`、`GPS1_ver.pdf/.png` 等、`GPS1_gps.dat` | 输出目录 |
| InSAR | `AT099_los_sdm.pdf/.png` 等 | 输出目录 |

InSAR 图名直接使用 `.inp` 中**观测文件去掉最后一个扩展名**的 basename，例如 `../InSAR/AT099_los_sdm.dat` → `AT099_los_sdm.png`；所选数据集的前缀须互不相同。GPS 按所选组在 `.inp` 中的先后顺序从 1 编号，`hor/ver` 分别表示水平/垂向；例如 `-g 3,4 -g 1,2` 仍将 1/2 组命名为 `GPS1`、3/4 组命名为 `GPS2`，只选一个组时编号为 `GPS1`。没有 U 分量时不生成 `ver` 图。

三种绘图入口每次都同时生成 PDF 和 **600 dpi PNG**，无需指定格式；重跑覆盖同名图。GPS/InSAR 地理坐标轴使用十进制度（例如 `34.5°N`）；InSAR 面板与色标用 `obs/fit/res`，GPS 图例用 `obs/fit`。GPS/InSAR 直接由模型计算覆盖层，不要求先生成角点文件。合并 GPS 表缺失分量写 `NaN`，不参与已有分量的绘制。

## 棋盘工作流

```bash
python Script/make_sdm_checkerboard.py maduo/Inv3/sdm2025_notri.inp \
    -o maduo/Inv3/checkerboard.inp --cell-size 15 9 --high-slip 3 --rake 15
python Script/run_sdm_checkerboard.py maduo/Inv3/checkerboard.inp --noise-scale 0 --seed 0
python Script/plot_slip.py maduo/Inv3/checkerboard.inp
python Script/plot_slip.py maduo/Inv3/invwork_checkerboard.inp
```

先核对 `.inp` 的依赖文件。当前 Maduo 输入引用的 `../ZHYRELAX.txt` 尚未提供；运行前须准备松弛因子表。本次验证在临时副本使用仓库 `SDM2025/InputFile/sdm2025_example_1/ZHYRELAX.txt`，未修改原输入。完整步骤、科学设置和指标见 [棋盘说明](checkerboard_guide_zh.md)。

## 文件列与科学约定

| 文件 | 列顺序 | 表头 |
| --- | --- | --- |
| 转换器输入 | `lon lat displacement c_up c_north c_east sigma` | 默认无，`--skiprows` 可指定 |
| 固定方向观测 | `lat lon displacement sigma` | `.inp` 的 `nheader` 行 |
| 逐点方向观测 | `lat lon displacement sigma incidence azimuth` | 同上；转换器输出无表头 |
| 拟合输出 | `lat lon observation residual prediction correction` | 一行 |
| 滑动输出 | `lat lon depth x_local y_local length width slip_strike slip_down_dip amplitude strike dip rake [...]` | 一行，空行分段 |

六列观测与六列拟合含义不同。GPS/InSAR 图中 `obs` 为校正后的观测（第 3−6 列），`fit` 为滑移预测（第 5 列），`res` 为两者之差（第 3−6−5 列）；GPS 导出表的 `*_obs`、`*_fit`、`*_res` 也采用这一定义。原第 4 列未扣 correction，不能直接作为校正后的残差。自动色标范围和 GPS 箭头比例按校正后的观测及滑移预测计算。位移/误差不做隐式转换，`datunit` 为米/输入单位，图例由其给出 m/cm/mm 或数值比例。角度为度，深度/局部坐标/尺寸为 km，滑动为 m。

投影为 `d=U*cos(i)+N*sin(i)*cos(a)+E*sin(i)*sin(a)`；入射角自向上方向起算，方位角自北顺时针，不自动反转 LOS 符号。输出滑动为 `S*cos(rake)`、`-S*sin(rake)`，内部第二分量为上倾。当前反演以等面积或近似等面积子断层为前提，脚本不改变网格或增加面积校正。滑动图局部球面近似的半径 6371.0088 km 与校正矩阵的半径分别保留。

```bash
python Script/insar_to_sdm.py raw_insar.txt insar_sdm.dat
# 输入方向余弦为 ENU、有两行表头：
python Script/insar_to_sdm.py raw_enu.txt insar_sdm.dat -E 4 -N 5 -U 6 --skiprows 2
```

转换器仅恢复方向余弦的方向，接受原有 0.001 的模长舍入误差；输出无表头，应配 `nheader=0`、方向标志 0。保持位移/误差单位、符号和行序。

此前脚本整理的实际反演结果见 [Maduo 结果说明](../maduo/Validation/script_refactor/README.md)。其中最终图片已按当前 600 dpi、十进制度和命名规则更新；测试夹具、重复旧图与中间试跑已清理，保留最终结果及重现所需输入。此次绘图更新未重新执行反演或旧 zhy 专用检查。

## 从反演输入生成校正矩阵

只运行 `make_sdm_corrections.py`；另外两个文件是 GPS/InSAR 数值辅助模块。先用 `--list` 查看 `.inp` 中从 1 开始的数据集编号、行区间和方向，再分别指定 GPS 组和 InSAR 数据集：

```bash
python Script/make_sdm_corrections.py joint.inp --list
python Script/make_sdm_corrections.py joint.inp -o correction.grn \
    -g 1,2,3 offset-euler -g 4,5 euler -g 6,7 offset -i 8 ramp2
# 仅校正两条 InSAR，其他观测行保留为零：
python Script/make_sdm_corrections.py joint.inp -o ramps.grn \
    -i 8 ramp1 -i 9 ramp2 --scale-km 100
# 数据路径以运行 SDM 的目录为准；默认是 .inp 所在目录：
python Script/make_sdm_corrections.py inputs/joint.inp --workdir . --list
```

| 选项 | 含义与模式 |
| --- | --- |
| `-g IDS MODE` | 一个含 2 或 3 个分量数据集的 GPS 组；`offset`、`euler` 或 `offset-euler` |
| `-i ID MODE` | 一条独立 InSAR；`ramp0`、`ramp1`、`ramp2` 或 `ramp3` |

`-g/-i` 可以重复；数据集不能重复选择。未指定的数据集不增加参数列，其观测行在校正矩阵中全部为零。上例的 1/2/3 是一组 GPS，包含偏移和旋转；4/5 是另一组 GPS，只有旋转；6/7 是第三组 GPS，只有偏移；8 是二阶 InSAR 多项式。

**GPS 的方向与列序：** 从 `.inp` 的固定 incidence/azimuth 判定正 N/E/U：N 为 `(90°,0°)`，E 为 `(90°,90°)`，U 为 `incidence=0°`，等价的整周方位角同样接受。组内分量不能重复，逐点变化的 LOS 方向不能作为 GPS 分量。文件名和 `-g` 内的序号排列不决定方向；各分量可以缺测或乱序，每行仍使用自身经纬度。

组内参数按 `b_N,b_E,b_U,omega_X,omega_Y,omega_Z` 排列，只保留该模式启用的非零列。NEU 的 `offset-euler` 为六列；NE 为五列，不生成全零的 `b_U`。N/E 共用旋转参数，U 在共享旋转列上保持零响应。GPS 偏移单位 m，旋转参数单位 rad；计算沿用半径 6371000 m 的球体及 `omega × r`。整组响应不超过 `8*eps*6371000 m/rad` 的旋转轴不创建参数，并在输出中记录。

**InSAR 多项式：** `ramp0..ramp3` 分别产生 1/3/6/10 列，各数据集独立居中和配置次数。保留原公式：以平均纬度／经度为原点，`x=6371*cos(lat0)*(lon-lon0)/scale_km`、`y=6371*(lat-lat0)/scale_km`，角度差用弧度，x/y 分别向东／北。列序是 `1,x,y,x²,xy,y²,x³,x²y,xy²,y³` 的对应前缀。系数单位 m，不施加 LOS 投影；脚本仅生成设计矩阵，不拟合或扣除观测趋势。

**排列与 SDM 接入：** 校正块按其首个数据集在 `.inp` 中的位置排列，与命令行选项顺序无关；GPS 组内部使用上述物理参数顺序。观测行严格保持 `.inp` 和原始文件顺序，允许 GPS 与 InSAR 交错。输出为一行 JSON 表头及 `nobs × ndpar` 数值矩阵：`groups` 记录类型、序号、模式及列区间，`datasets` 记录观测行、所属块及非零列，`columns` 记录物理参数、单位和使用该列的数据集。

矩阵不乘数据权重、`datunit` 或 `dparunit`，不做列归一化。终端打印 `ndpar 'matrix_path'` 及列说明；将其填入 `.inp`，按列序提供物理参数上下界，并在输出文件列表末尾加入校正参数文件。脚本不改写 `.inp` 或观测数据。修复后的 SDM2025 可同时使用校正参数和 `izhy=1`。

## 为 DGRN2020 提取速度模型

依赖 NumPy 和 Matplotlib。四个位置参数依次为 `mode lat lon output`，纬度在前、经度在后，单位为度，经度归一化到 `[-180, 180)`。两种模式都用 `--model` 指定输入：CRUST1 为包含 `crust1.bnds`、`crust1.vp`、`crust1.vs`、`crust1.rho` 的目录；USTC 为采用地表参考深度的五列模型文件。所有相对路径均从启动目录解析。

```bash
python3 Script/make_dgrn_model.py crust1.0 34.5 98.5 crust1_dgrn.dat \
    --model Crust/crust1.0
python3 Script/make_dgrn_model.py ustc2.0 34.25 98.25 ustc2_dgrn.dat \
    --model Crust/USTClitho2.0/USTClitho2.0.txt
```

输出含 `#` 注释、模型数据行数及五列 `no depth[km] vp[km/s] vs[km/s] rho[g/cm^3]`。将它替换到 `DGRN2020/InputFile/dgrn2020-example.inp` 的 `GLOBAL MODEL PARAMETERS` 模型段，即原行数 `7` 及后面的模型记录；保留前面的观测深度、距离／源深度采样、积分精度和输出路径，并按研究需要配置。这个 `.dat` 是模型段，不能作为完整 `.inp` 直接交给 DGRN。注释全部从首列 `#` 开始，无空行，与 `skipdoc.f` 兼容；文本使用 UTF-8 以记录用户提供的路径，数值记录仍为 ASCII。注释记录实际输入文件的绝对路径；模型或图片输出均禁止覆盖用户提供的输入模型文件。

同时在输出目录保存 `<output_stem>_velocity.png`：上述例子分别生成 `crust1_dgrn_velocity.png` 和 `ustc2_dgrn_velocity.png`。横轴为速度（km/s），红线为 Vp、蓝线为 Vs；纵轴为相对当地地表的深度（km），从顶部的 0 向下增加。图保留界面跳变，显示至底部半空间的上边界，不人为延长深度范围。梯度段按 DGRN 的连续目标剖面绘制：先线性插值 `rho`、`rho*Vp^2` 和 `rho*Vs^2`，再还原 Vp、Vs；曲线采样仅用于绘图，不参与 DGRN 的子层离散或数值输出。图片直接保存，不打开 GUI 窗口。

**正确性关键约定：**

- [CRUST1.0 官方模型](https://igppweb.ucsd.edu/~gabi/crust1.html)按 1° 单元取值，不对各层界面做空间插值。零基索引为 `ilat = floor(90-lat)`、`ilon = floor(180+lon)`，沿用 `getCN1point.f` 在整数纬度／经度边界取南侧／东侧单元的行为；南极边界归入最南单元，180° 经线归入 −180° 单元。输出注释记录实际单元中心。
- `crust1.bnds` 为海平面参考的界面海拔 `b_i`，单位 km；向下深度为 `z_i = b_0 - b_i`，层厚为 `b_i - b_(i+1)`。保留有正厚度的水以外各层（包括实际存在的冰层）、原始 Vp/Vs/密度及 Moho 以下地幔。零厚度层无需参数；速度突变界面在同一深度输出上下两侧值，连续界面只写一条。非零厚度水层会报错，避免将流体写入固体内核或擅自改变自由表面。
- [USTClitho2.0 作者说明](https://github.com/ShouchengHan/USTClitho2.0)区分地表参考和海平面参考模型。用户应通过 `--model` 指定地表参考的五列文本（`lon lat depth Vp Vs`），例如本地的 `USTClitho2.0.txt`，以适配 DGRN 的当地自由表面 `z=0`；文件名不能确定深度参考，需要用户核对。这个本地文本实际范围为经度 72–136°、纬度 18–54°，水平间隔 0.5°，深度节点为 `0, 5, 10, 15, 20, 30, 40, 60, 80, 100, 120, 150 km`；脚本读取用户文件的实际网格和深度，不补造缺失节点。每个深度按经纬度双线性插值 Vp、Vs，禁止域外外推；末节点的参数向下作为常数半空间。不会人为加入 Moho 突变。
- USTC 的密度按 [Brocher (2005), 式 (1)](https://pubs.usgs.gov/publication/70027956)计算：`rho = 1.6612*Vp - 0.4721*Vp^2 + 0.0671*Vp^3 - 0.0043*Vp^4 + 0.000106*Vp^5`，Vp 用 km/s，rho 用 g/cm³。[SCEC 的实现](https://strike.scec.org/scecpedia/UCVM_Density_Formula)给出相同公式；[USGS 的关系说明](https://pubs.usgs.gov/sir/2023/5061/sir20235061.pdf)给出 1.5–8.5 km/s 的速度范围。先插值 Vp，再计算密度。公式源于地壳岩石经验拟合，应用于上地幔节点也是显式的经验近似，不是 USTC 提供的实测密度。
- 从代码可确定：`dgmain.f` 将这些单位换算为 SI，并计算 `mu=rho*Vs^2`、`lambda=rho*(Vp^2-2*Vs^2)`。不同深度记录之间，DGRN 实际线性插值的是 **lambda、mu 和 rho**，再由 `dgsublay.f` 按 `dgalloc.f` 的 5% 参数变化尺度拆成均匀子层；并非直接线性插值 Vp/Vs。脚本检查正密度、正速度、`lambda>0`、深度顺序，并拒绝 DGRN 不接受的完全均匀模型。

数据读取和水平插值属于模型处理，重复界面记录、末行半空间及五列输出属于 DGRN 输入约定。将局部三维模型剖面用于 DGRN，是横向均匀、各向同性的一维分层弹性半空间近似；深度和断层几何需采用同一当地地表参考。界面、弹性模量、经验密度及底部半空间会影响静态差分 Green's functions，进而影响 SDM 位移预测与滑动反演。

**可复现性及验证：** CRUST1 输出保留有效层原参数和界面厚度；USTC 输出包含水平插值、密度估算及底部半空间延拓。正式反演前应核对输入文件、坐标与深度参考，并评估经验密度和底部半空间的影响。目录输入方式不改变模型数值或绘图行为。
