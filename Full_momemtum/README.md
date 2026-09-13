# 论文图 2、图 3 的传输线模版复现

当前复现层与共享传输线模板同步为 **V3.1 / 3.1.0**。

本目录使用 `../Transmission line` 中的 `tl_build_model`、`tl_pwe_*`、
`tl_tmm_bands`、`tl_fdtd1d`、`tl_fdtd_gaussian_k_scan` 和
`tl_fdtd_fft_bands`，尝试复现 arXiv:2604.17408v1 中可由一维
传输线模型计算的面板：图 2(d–j) 和图 3(d–i)。图 2/3(a–c) 是样品照片与
PCB 三维示意图，不是数值求解器输出，因此不在复现范围内。

## 运行

在 MATLAB 中进入本目录并执行：

```matlab
run_reproduction
```

默认执行完整的 PWE/TMM/FDTD 计算，并把 PNG 和 MAT 结果写入 `outputs/`。
第一次检查环境时可以使用快速网格：

```matlab
results = reproduce_figures_2_3(struct( ...
    'quick',true,'runFields',true,'runPhaseMap',true, ...
    'runFftBands',true, ...
    'saveOutputs',true));
```

也可以只验证能带求解器：

```matlab
results = reproduce_figures_2_3(struct( ...
    'runFields',false,'runPhaseMap',false,'runFftBands',false, ...
    'saveOutputs',false));
```

## 参数设置与共享模板

日常调整集中在 `run_reproduction.m` 顶部：计算开关、PWE/TMM 网格、FDTD 时间采样、FFT 波包宽度、链长、探针位置和输出设置都可直接修改。`[]` 使用 `quick` 对应的预设；显式数值优先于预设，例如：

```matlab
results = reproduce_figures_2_3(struct( ...
    'quick',true,'kCount',81,'pweOrder',5,'pweSamples',256, ...
    'tmmSlices',256,'stepsPerPeriod',128, ...
    'fftKCount',31,'fftAnalysisPeriodCount',8, ...
    'saveOutputs',false));
```

论文物理参数仍统一保存在 `reproduce_figures_2_3.m` 前部的 `paper_snapshot`，默认值保持原论文设置。共享模板的通用入口 `run_tl.m` 有自己的参数区；本复现层使用这里的论文参数直接调用公共求解函数。

模板精简后仍须保留 `Transmission line/private/tl_internal.m`。复现入口会检查七个公共求解器的解析路径和此内部工具文件，并将路径记录在 `results.templateFiles`。器件清单筛选文件和独立传输线验证文件已移除，复现流程不依赖它们。

本次同步后已在 MATLAB R2026a Update 3 运行完整默认 `run_reproduction`：`quick=false`，场图、相图、FFT 和输出均开启，成功生成 `outputs/` 中的 6 张 PNG 与 `reproduction_results.mat`。另检查了手动覆盖网格、时间步数和探针设置，以及调用结束后的 MATLAB 路径恢复。

## 从论文录入的参数

| 图 | 拓扑 | 参数 |
|---|---|---|
| Fig. 2 | SSPP | `w=4 mm`, `C0=19.8 pF`, `DeltaC=2.38 pF`, `f_r0=371 MHz`, `f_m=575/675/725 MHz`, `Vdc=14 V`, `Cvar=12 pF` |
| Fig. 3 | CROW | `w=12 mm`, `L0=9.2 nH`, `C0=27.8 pF`, `DeltaC=5 pF`, `f_m=700 MHz`, `Cblock=200 pF`, `L_s=165 nH`, `f_col=315 MHz`, `Vdc=10.8 V`, `Cvar=17 pF` |

代码沿用模版的 SI 单位和 `exp(i*k*x-i*omega*t)` 约定，因此
`Im(omega)>0` 表示增长。论文把条带间距记作 `w`，但没有另行给出晶格常数；
复现按模版的显式假设取 `a=w`。

## 输出与验证内容

- `figure2_bands.png`：SSPP 静态色散，以及三个调制频率下的复 Floquet 带；
- `figure2_fdtd_fft.png`：三个调制频率下，逐 `k_c` 有限宽度复高斯波包、有限链完整 Q/Φ 推进和多个固定 V 探针得到的实频响应；
- `figure2_fields.png`：三个调制频率下的有限链电流强度（`|I|^2` 是
  `|Hz|^2` 的电路代理）；
- `figure3_bands.png`：CROW 静态色散、`Q-kappa` 相图和论文所称的
  700 MHz 全动量带隙检验；
- `figure3_fdtd_fft.png`：CROW 的有限链多探针 V(t) FFT 响应与一列代表性 V(x,t)；
- `figure3_fields.png`：三个激励位置的 CROW 谐振支路电流强度；
- `reproduction_results.mat`：参数、带隙范围、PWE/TMM 误差、有限链场包络速率及绘图数据。

每个理论动态能带都用 PWE 和 TMM 作独立交叉核对；SSPP 以密集 PWE 为主，
含有限 `Cblock` 的四状态 CROW 则以不会误选低频寄生分支的 TMM 为主。有限链部分
直接调用 `tl_fdtd1d`，在约 32 ns 开启时间调制并计算到 70 ns。图中的电流
只是局域磁场的电路代理，不能解释为 PCB 三维全波磁场。

新增 FDTD–FFT 图不复制逐 k 初值或推进代码，而是直接复用传输线模板的
`tl_fdtd_gaussian_k_scan`、`tl_fdtd1d` 和 `tl_fdtd_fft_bands`。FFT 使用
`[start,end)` 整数周期、周期型 Hann 窗、多固定 V 探针非相干功率和完整物理频率
到第一 Floquet 区的显式折叠；同时保存 raw/折叠功率、未归一化列功率、有效列掩码
和窗/采样元数据。功率采用 Hann 相干增益校正，使格点峰值不随零填充改变；做谱积分仍须乘频率 bin 宽。SSPP 的 `k_c=0` 声学初值用显式方向的 `k→0` 阻抗极限并核查定向功率；重复的有限链稳定性本征审计只在模型快照完全一致时复用，每个 `k_c` 的完整 Q/Φ 推进仍独立执行。每列主峰先独立从响应谱选出，再与最近 TMM 实频率比较，验证指标
不会用理论目标反选峰。横轴严格标为高斯源中心 `k_c`，谱线宽不解释为
`Im(omega)`。场图中返回的 `fittedFiniteChainEnvelopeRateHz` 同样只是含传播、端口、拍频和泵浦的有限窗范数速率，不是 bulk `Im(omega)/(2*pi)`。

## 论文未报告的信息与限制

论文没有给出完整互感、串/并联损耗、源波形/脉宽、端口阻抗、有限样品精确
单元数及泵浦逐单元误差。本复现因此采用以下可追踪假设：`S=0`、`Rs=Gp=R0=0`、`Cpar=0`（论文 `C0` 按有效总电容解释）、
50 ohm 匹配端口、短时高斯电流源、Fig. 2 使用 97 个节点、Fig. 3 使用 33 个
节点。它们只用于验证模版能否定性产生“带隙随泵频扩展”和“CROW 宽动量
不稳定带及强局域化”，不能当作实验 BOM 或逐像素复刻。

论文对 Fig. 3 还存在一个需要保留的建模差异：正文用
`f_col=1/(2*pi*sqrt(L0*C0))`（相当于 `Cblock=Inf`）解释 315 MHz 起点，
但实际又给出与 `L0` 串联的 `Cblock=200 pF`。模版完整有限电容模型预测静态
起点约 336 MHz，而不是 315 MHz；有限 `Cblock` 在给定
`DeltaC=5 pF, f_m=700 MHz` 下把不稳定区扩展到约 `0...0.83 pi/a`，但仍未
覆盖区边界。独立灵敏度试算表明，把幅度提高到约 `6 pF` 才能在同一电路
模型中得到全区不稳定。代码在静态图中同时画出理想无限电容和 200 pF 修正，
并把这一区别写入结果结构，没有通过暗改参数来隐藏它。因此当前验证结论是：
模版稳定、不同求解器互相吻合，并能复现 Fig. 2 的定性趋势与 Fig. 3 的强局域
增长；但仅凭论文已报告参数，不能定量复现其 Fig. 3(f) 的全动量带隙声明。

FDTD–FFT 还包含论文没有报告的激发与测量假设。默认值可通过
`fftKCount`、`fftAnalysisPeriodCount`、`fftCellCount`、
`fftPulseIntensityFwhmCells`、`fftProbeOffsets`、`fftZeroPaddingFactor`、`fftZeroKPropagationDirection` 覆盖。
科研使用必须分别检查波包 FWHM、探针位置、链长/边界距离、时间步和分析周期数
收敛；零填充只细化绘图网格。
