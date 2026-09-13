# Transmission line：SSPP/CROW 平台通用电路仿真

当前模型与根仓库同步为 **V3.1 / 3.1.0**。

本目录把根目录的麦克斯韦求解流程重构为离散传输线/LC 网络流程：PWE 与时间 Floquet TMM 求复准频率，有限链 FDTD 求电压/电流场，逐 `k_c` 有限宽度高斯波包与固定电压探针重建实准频率响应。内部单位统一为 SI，相位约定为

\[
\exp(ikx-i\omega t),\qquad \lambda=\exp(-i\omega T),
\]

所以 `Im(omega)>0` 表示增长。

本目录面向与 [参考论文](../Full_momemtum/2604.17408v1.pdf) 相同的 SSPP/CROW 实验平台，提供通用、可配置的等效电路模型。论文数值仅作默认示例，不要求用户沿用，也不以得到论文中的带隙形状作为求解器正确性的标准。实际样品应覆盖晶格常数、R/L/C/G、互感、调制与端口参数；`allowAssumptions=true` 允许使用尚未标定的示例值。

## 文件与入口

- `tl_build_model.m`：SSPP/CROW 的唯一物理参数源和来源快照。
- `tl_pwe_fourier.m`、`tl_pwe_bands.m`：时间 Fourier 系数与 block-Toeplitz PWE。
- `tl_tmm_bands.m`：固定 Bloch 波数的时间单周期矩阵。
- `tl_fdtd1d.m`：有限离散链的 Q/Φ leapfrog 推进。
- `tl_fdtd_gaussian_k_scan.m`：逐 `k_c` 构造有限宽度复高斯电压波包并调用完整有限链 FDTD。
- `tl_fdtd_fft_bands.m`：多固定 V 探针时间 FFT、物理频率保留和显式 Floquet 功率折叠。
- `tl_bloch_fft_bands.m`：逐 k、同调制相位采样的无限周期体辅助基准，不作为实验式主图。
- `tl_xt_fft_bands.m`：一次端口宽带激励的有限链 signed x–t FFT 诊断工具；横轴语义不同于高斯源中心扫描。
- `tl_fit_parameters.m`：基于静态色散、阻抗、衰减和锚点的受约束反演接口。
- `run_tl.m`：统一示例入口，选择 PWE、TMM、有限链场或 FDTD–FFT。

当前共 **13 个文件**：顶层 12 个，`private/` 内 1 个。日常计算从 `run_tl.m` 开始；内部小工具统一放在 `private/tl_internal.m`，本页同时收录使用说明和历史设计记录。

在本目录运行：

```matlab
pwe = run_tl('pwe');               % pwe.pweBands
tmm = run_tl('tmm');               % tmm.tmmBands
fieldResult = run_tl('fdtd_field'); % fieldResult.field
fftResult = run_tl('fdtd_fft');     % fftResult.fftBands / fftResult.scanResult
```

## 调整仿真参数

直接打开 `run_tl.m` 顶部的 **“参数设置区”** 修改数值即可。物理电路字段以 `physical.` 开头；仿真设置以 `simulation.` 开头，按四种模式分组，旁边均有中文含义和单位。

| 要调整的内容 | 对应字段 |
|---|---|
| 电路拓扑、晶格与链长 | `physical.topology`、`a`、`cellCount` |
| 电感、电容、损耗与互感 | `physical.Ls`、`C0`、`Cpar`、`Rs`、`Gp`、`mutualS`；CROW 另有 `L0`、`R0`、`Cblock` |
| 调制频率、幅度、波形与相位 | `physical.fmHz`、`deltaC`、`modulationType`、`modulationPhase`、`dutyCycle`、`phaseByCell`、`amplitudeScaleByCell` |
| 端口阻抗 | `physical.Zsource`、`Zload` |
| 波数范围和点数 | `simulation.kaOverPi`，直接修改 `linspace` 或填写自定义向量 |
| PWE / TMM 精度 | PWE 的 `Mtime`、`Nt`；TMM 的 `temporalSlices` |
| FDTD 时长与采样 | `stepsPerPeriod`、`simulationPeriods`、`recordEvery`、`precision` |
| 边界和调制时段 | `boundaryType`、`modulationEnabled`、`modulationStartPeriods`、`modulationEndPeriods` |
| 场仿真的脉冲源与初值 | `source`、`pulseAmplitude`、`pulseCenterPeriods`、`pulseWidthPeriods`、`carrierFrequencyHz`、`initialState` |
| FFT 波包与探针 | `pulseIntensityFwhmCells`、`voltageAmplitude`、`centerNode`、`probeOffsets` 或 `probeNodeIndices` |
| FFT 时间窗和显示 | `analysisPeriodRange`、`zeroPaddingFactor`、`dynamicRangeDb`、`showFigures` |

**物理量采用 SI**：电感 H、电容 F、电阻 Ω、电导 S、长度 m、频率 Hz、相位 rad。仿真时间设置用调制周期数表示，波数用 `ka/π` 表示。留为 `[]` 的物理值采用对应拓扑的原示例值；可直接填入自己的设计值。`Cpar` 是在 `C0` 之外另加的寄生电容。

也可以用第二、第三个参数分别覆盖物理和仿真设置，方便批量扫参：

```matlab
physicalCfg = struct('topology','sspp', ...
    'a',5e-3,'Ls',40e-9,'C0',20e-12, ...
    'deltaC',2e-12,'fmHz',650e6,'cellCount',256);
simCfg = struct('kaOverPi',linspace(0,1,41), ...
    'stepsPerPeriod',256,'simulationPeriods',12, ...
    'pulseIntensityFwhmCells',16,'probeOffsets',[-4 0 4], ...
    'analysisPeriodRange',[2 12],'zeroPaddingFactor',4);
result = run_tl('fdtd_fft',physicalCfg,simCfg);
```

只需填写需要覆盖的字段。嵌套结构体也按字段合并，例如 `simCfg.source = struct('node',10)` 只改变源的位置；拼错参数名会报错。自定义源使用 `simCfg.source.waveformFcn = @(t) ...`，输入 `t` 为秒，输出为戴维南开路电压 V 或电流源电流 A；此时取代内置高斯脉冲。`initialState` 可设置 `V0/Q0`、`IHalf0/PhiHalf0` 和 CROW 的 `I0Half0/Qblock0`，同一对共轭初值只设置其中一种。

修改物理参数后，步长按新的调制周期和电路稳定步长重新计算。`stepsPerPeriod` 是每周期最少步数，必要时自动加密；`simulationPeriods` 必须为整数，FFT 至少两个周期。FFT 默认波包中心、相对探针位置和分析时间窗随链长、仿真时长更新。若填写了绝对 `centerNode/probeNodeIndices`，则使用该指定位置；`analysisPeriodRange` 指定的窗口必须位于仿真范围内，包含至少两个整数调制周期，并与记录时刻对齐。

返回值中的 `physicalCfg/simCfg` 保留输入设置，`model` 给出实际物理参数，`fdtdCfg` 或 `scanCfg/fftCfg` 给出换算后的实际秒制配置。`showFigures=false` 可关闭绘图；`run_tl` 不传参数时仍执行 PWE。

旧入口迁移：`run_tl_pwe` → `run_tl('pwe')`，`run_tl_tmm` → `run_tl('tmm')`，`run_tl_fdtd_field` → `run_tl('fdtd_field')`，`run_tl_fdtd_fft` → `run_tl('fdtd_fft')`。新入口是函数，结果通过返回值访问；它不会清空调用者工作区或关闭已有图窗。

核心函数只使用 Base MATLAB，不依赖根目录函数、工作区缓存或 MAT 文件。`private/tl_internal.m` 以局部函数集中实现参数校验、时间分层、本征矢归一化、模式匹配、静态电路色散和 FFT 功率折叠；复制本模块时须连同 `private/` 一起复制。

本次文件合并记录及此前审查、设计方案均见本页末尾。数值求解器的名称、输入和输出保持不变，论文目录继续使用原有接口。器件清单筛选已移除，实际设计值直接通过参数设置区输入。

## 统一模型

最小建模方式是：

```matlab
physicalCfg = struct('topology','sspp','allowAssumptions',true);
model = tl_build_model(physicalCfg);
```

`topology` 可为 `sspp` 或 `crow`。常用覆盖字段为 `a`、`Ls`、`mutualS`、`Rs`、`C0`、`Cpar`、`deltaC`、`Gp`、`fmHz`、`Zsource`、`Zload`、`cellCount`；CROW 另有 `L0`、`R0` 和 `Cblock`。总节点电容定义为 `C(t)=C0+Cpar+deltaC*f(t)`：`C0` 是名义调制支路，`Cpar` 是独立提取的加性寄生。论文所报 `C0` 被视为有效总值，因此论文种子取 `Cpar=0`，另设非零 `Cpar` 时必须避免重复计入寄生。每单元泵浦误差通过 `phaseByCell` 和 `amplitudeScaleByCell` 指定。

内部状态不是直接的 V/I，而是整数时间节点的电荷 Q 和半整数时间支路的磁链 Φ。这样在理想电容时间界面，Q/Φ 连续而 V/I 可以跃变，不会遗漏时变电容的泵浦项。`model.snapshot` 不含函数句柄，可直接随结果归档。

SSPP 采用串联电感（含相邻互感）和并联时变电容；CROW 在此基础上增加与节点电容并联的 `R0–L0–Cblock` 串联支路。`Cblock=Inf` 保留理想电感支路极限，有限 `Cblock` 则完整保留两对动态模式。

`derived.staticCenterFrequencyHz/staticBoundaryFrequencyHz` 是实际配置的无损上支带心/带边频率，包含有限 `Cblock`。兼容字段 `fcolHz/provisionalBoundaryFrequencyHz` 仍表示忽略隔直电容的理想参考值。损耗存在时，复本征频率由 PWE/TMM 计算。

## PWE 与 TMM

```matlab
k = linspace(-pi/model.cell.a,pi/model.cell.a,181);
pweCfg = struct('Mtime',5,'Nt',256);
fourier = tl_pwe_fourier(model,pweCfg);
pwe = tl_pwe_bands(fourier,model,k,pweCfg);

tmmCfg = struct('temporalSlices',1024);
tmm = tl_tmm_bands(model,k,tmmCfg);
```

PWE 返回原始 Floquet 副本、折叠谱、中心谐波/可观测权重、选中分支和左右本征矢条件数。选带时同时检查频差与谐波平移后的本征矢，排除同一模式的重复副本，并保留独立的简并模式。TMM 对方波使用精确常值层，对正弦波使用中点 `expm` 切片。两者都不在简并点强行赋予物理分支身份；提高 `Mtime/Nt` 或 `temporalSlices` 后应做集合意义的收敛比较。

## 有限链 FDTD

```matlab
fdtdCfg = struct();
fdtdCfg.dt = model.modulation.period/256;
fdtdCfg.nSteps = 8*256;
fdtdCfg.boundaryType = 'matched';  % open/matched/periodic/short
fdtdCfg.modulationEnabled = true;
fdtdCfg.source = struct('type','thevenin','node',1, ...
    'impedance',50,'waveformFcn',@(t) exp(-((t-1e-9)/0.2e-9).^2));
field = tl_fdtd1d(model,fdtdCfg);
```

`IHalf0/PhiHalf0` 定义在 `t=-dt/2`。结果显式分开：

```text
field.node.x, field.node.t, field.node.V, field.node.Q
field.branch.x, field.branch.tHalf
field.branch.IHalf, field.branch.PhiHalf, field.branch.IAtNodeTime
```

`IAtNodeTime` 是相邻两个半时间电流的中心平均，允许与节点时间数据共同绘图或做 x–t FFT。内部推进始终为 double，`precision='single'` 只压缩历史数组。稳定性强制 `dt*omegaMaximum<=1.8`。逐 `k_c` 扫描只复用带完整模型快照和边界拓扑的 `stabilityAudit`，不会省略任何有限链推进。`open` 表示电路开路端，并非无反射空间边界；`matched` 只是按给定端口阻抗加终端电导，并非对所有频率都无反射。戴维南源位于任一端点时，其 `source.impedance` 取代该端终端阻抗；位于内部节点时，它是额外的局部驱动支路。`waveformFcn` 是发生器开路电压，不能直接当作节点电压。

`field.energy` 给出源功、泵浦功、串联损耗 `seriesDissipation`、CROW 谐振支路损耗 `resonatorDissipation`、并联及端口损耗。功率积分使用时间中点，物理能量账本残差应随 `dt` 减小收敛。`field.resonator.IAtNodeTime` 与节点时间对齐，便于比较 CROW 的空间—时间电流分布。

`I` 只是局域磁场的电路代理，`V` 只是电场代理；两者不等于 PCB 的三维全波场。

## FFT 输入约束

数值诊断入口 `run_tl('fdtd_fft')` 对每个高斯源中心 `k_c` 独立构造具有指定强度 FWHM 的复电压波包，用波包中心处的瞬时局域单胞模态补全 Q/Φ（CROW 还补全谐振器状态），调用 `tl_fdtd1d` 推进完整有限链，只把多个固定节点的复电压 `V(t)` 交给 FFT。若 `phaseByCell/amplitudeScaleByCell` 使初始电容非均匀，代码仍用每节点实际电容令 `Q_i=C_iV_i`，保证指定的 `V(x,0)` 精确成立，同时警告其余伴随状态只是中心局域窄带近似。无损模型的群速度在邻近 k 用电路能量内积连续跟踪同一模态；有损模型会明确标记这只是右本征矢连续性启发式，例外点附近应改用端口激励或双正交分析。半时间电流包络再按离散 leapfrog 群速度回退半步；SSPP 的 `k_c=0` 模式用 `zeroKPropagationDirection` 指定的 `k→0` 阻抗极限并核查定向功率，若有损/过阻尼模型没有可分辨传播方向则拒绝伪造“单向”初值：

```matlab
scan = tl_fdtd_gaussian_k_scan(model,scanCfg);
bands = tl_fdtd_fft_bands( ...
    scan.probeSignals,scan.time,scan.k,fftCfg);
```

时间窗强制采用 `[start,end)` 的无重复端点、至少两个整数调制周期和周期型 Hann 窗。程序先保留完整 Nyquist 区的 `rawOmega/rawPower`，再在未移位整数 DFT bin 上把相差整数倍 Ω 的功率显式累加到 `[-Omega/2,Omega/2)`；奇偶采样数都不依赖 reshape 假设。多个固定 V 探针的功率非相干相加，降低单点位于场节点导致的漏支。

结果同时返回 `foldedPower`、`rawPower`、未归一化 `rawColumnPower`、`activeKMask`、全局/逐列归一化功率和窗/采样元数据。所有 FFT 功率使用周期 Hann 的相干振幅校正；格点复指数的峰值不随零填充因子改变，连续谱积分则必须乘相应的频率 bin 宽（x–t 谱乘 k–ω bin 面积）。逐列归一化只用于观察峰位；零填充只改变绘图间距，原生归一化频率分辨率仍是 `1/analysisPeriodCount`。横轴是有限波包的中心 `k_c`，每列含宽度约由 FWHM 决定的 Bloch 波数组合，因此只能称为有限源、有限链、有限窗响应，不能当成无限体精确本征值，也不能从线宽读取 `Im(omega)`。

与实验的一次局部激励、逐位置时域扫描对应时，应使用 `tl_fdtd1d` 加 `tl_xt_fft_bands` 分析 signed x–t 数据；其可选 `maximumPhysicalOmega` 只限制进入 Floquet 折叠的 raw 频率 bin，完整 raw 谱仍保留。`tl_bloch_fft_bands` 仍可作无限周期体数值回归。两者的横轴与边界条件必须分别标注，不能与上述主图混用。科研使用应分别改变波包 FWHM、探针位置、链长/边界距离、`dt`、分析周期数和零填充因子，确认峰位对前五项收敛且不把零填充误作分辨率提升。

## 与实验信号对应

| 实验量或操作 | 对应仿真 |
|---|---|
| 局部天线/端口注入脉冲 | `source.type='current'` 或 `'thevenin'`，设实际源位置、波形和阻抗 |
| 电压或电场探针 | `field.node.V`，电场比例需结合探针与结构标定 |
| SSPP 磁近场 | `field.branch.IAtNodeTime` 的局部电流代理 |
| CROW 谐振器磁近场 | `field.resonator.IAtNodeTime` 的局部电流代理 |
| 扫描空间—时间信号后求色散 | 对有符号 V/I 波形做 `tl_xt_fft_bands`，先看 `rawOmega/rawPower` |
| 理想无限周期结构的本征频率、增长率 | PWE/TMM，结合有限样品响应判断可观测性 |

做 FFT 时输入原始带符号的波形或复解析信号，不能输入 `abs(I).^2`：后者适用于场强图，会丢失相位并产生倍频。有限链长度、泵浦启动时刻、探针位置、采样窗和终端阻抗应与实验一致。真实磁探针通常接收多个局部电流的加权响应；绝对场强需加入探针传递函数，电路求解器本身不输出三维 `Hz`。

逐 `k_c` 的初始高斯波包扫描保留为独立数值功能，其横轴表示源中心波数；一次局部源实验的 x–t FFT 横轴来自空间采样，两种激励流程不可直接等同。`tl_xt_fft_bands` 的无调制参考数据必须另算，且应使用相同源、边界和采样网格。参考掩码只辅助识别激励覆盖，完整 raw/折叠功率仍保留。

## 参数反演

```matlab
fitData.staticDispersion = struct( ...
    'kRadPerM',kMeasured, ...
    'frequencyHz',fMeasured, ...
    'uncertaintyHz',sigmaF);
fitCfg.parameterNames = {'Ls','mutualS'};
fit = tl_fit_parameters(physicalCfg,fitData,fitCfg);
```

可用数据块和字段见 `help tl_fit_parameters`。`anchors.fcolHz/boundaryFrequencyHz` 使用实际有限 `Cblock` 电路的无损上支频率。只有色散时通常只能稳健确定 LC 组合。当前 `impedance.valueOhm` 只拟合参考尺度 `sqrt(Ls/(C0+Cpar))`，不是频率相关的输入阻抗、CROW 的 Bloch 阻抗或原始 S 参数接口；这些实验数据需要相应前向模型和去嵌处理后才能用于标定。要分离 `Rs/Gp/R0`，需要传播衰减、谐振线宽和时域衰减。`isLocallyIdentifiable=false` 时，不应引用单个最佳值作为实验参数。最终还应保留独立验证集。

## 进入实验参数阶段前仍需的数据

需要补充准确晶格常数与 PCB 层叠、变容管 C(V)/ESR/封装寄生、L/C 的 RF 阻抗与 SRF、未调制样品复 S11/S21、多长度衰减、逐单元复场，以及每单元泵浦幅相/上升沿。缺少这些数据时，本目录可以验证求解器和合成电路，但不能唯一确定实际 R/L/C/G/S。


## 文件合并与清理记录（2026-09-13）

文件总数由 **25 减为 13（减少 48%）**，顶层文件由 **19 减为 12**：

- 四个示例脚本合并为 `run_tl.m`，保留四种计算模式及原默认数值配置。
- 六个内部小工具合并为 `private/tl_internal.m`。
- 移除 `tl_select_components.m`，实际设计参数集中在 `run_tl.m` 顶部设置；第三个参数支持覆盖仿真设置。
- 移除独立的 `validate_tl_suite.m`，同步清理根目录验证入口对它的调用。
- `REVIEW.md` 与 `TRANSMISSION_LINE_IMPLEMENTATION_PLAN.md` 合入下方折叠附录，保留原文作为历史记录。

各求解器仍可单独调用；参数反演和三种 FFT 协议继续保留。数值求解方程及六个内部工具的计算与校验逻辑保持原样。

本次参数区调整后已在 MATLAB R2026a Update 3 实际运行：四种 `run_tl` 模式均以完整默认配置成功执行；另用自定义电路、源、时间步数、波包与探针检查了参数传递。`Full_momemtum/run_reproduction` 的完整默认流程（含场图、相图和 FFT）成功生成 6 张 PNG 和 1 个 MAT，手动网格覆盖也已生效。根目录默认检查 6/6 通过，全仓库 29 个 MATLAB 文件的 Code Analyzer 无问题。

以下是文件合并完成、移除独立验证文件之前，在 MATLAB R2026a Update 3 下的检查记录：

| 检查 | 结果 |
|---|---|
| 合并前后 PWE/TMM/FDTD 与三种 FFT 的完整结果对照 | 44/44 组 `isequaln` 一致 |
| 统一入口的四种完整默认算例 | 4/4 通过，数值输出与旧脚本一致；FFT 保留 81 个波数、5 个探针和 16 周期 |
| 新入口使用约定 | 无参数默认 PWE、字符串模式、物理参数覆盖、非法输入拒绝及保留已有图窗均通过 |
| 原传输线回归（未修改测试） | 18/18 通过 |
| 全仓库回归，包含论文复现调用链 | 8/8 通过，无跳过项 |
| 全仓库 Code Analyzer | 31 个 MATLAB 文件，零问题 |
| 修改格式检查 | `git diff --check` 通过 |

## 历史记录

以下内容保留合并前的设计与验收背景，其中旧文件结构、旧入口名称、已移除的验证、器件筛选脚本和阶段计划反映当时状态；历史命令不代表当前可执行入口，当前用法以本页上方及 `help run_tl` 为准。

<details>
<summary>上一轮精简与运行审查（原 REVIEW.md）</summary>

### 通用传输线模块：精简与运行审查

本轮以此前已经修改过的工作区代码为基准，检查公共接口、`private` 依赖、数值结果及默认入口。目标仍是 SSPP/CROW 实验平台的通用模型，物理参数保持可配置。

#### 发现并修复的问题

`tl_fdtd_gaussian_k_scan` 的短路端点检查原先使用
`any(probeNodeIndices == [1 nNode])`。这会导致：

- 三个及更多探针时，数组尺寸不一致，合法的内部探针配置无法运行。
- 两个探针时，端点检查依赖排列，例如 `[nNode,64]` 可能漏检短路端点。

现改为集合成员检查 `any(ismember(probeNodeIndices,[1 nNode]))`。
回归覆盖 1、2、3、5 个内部探针，以及包含左右短路端点的不同排列。
这一问题存在于本轮精简前的代码中。

#### 进一步精简

- `tl_fdtd_fft_bands` 与 `tl_xt_fft_bands` 共用 `private/tl_fold_power`，通过稀疏整数频率索引映射完成功率累加；保留奇偶网格、频率排序和各探针/通道维度。
- PWE 的整数参数、调制占空比复用已有 `tl_option` 校验，删除重复实现。
- 参数反演复用已构建的基础模型，每次目标函数评估只构建待拟合模型，减少重复计算。

非测试 MATLAB 源文件总行数从 **3872 减至 3834**，净减少 **38 行**；统计包含 `private`、注释和空行。新增回归代码单独计算。没有通过删除稳定性检查、模型快照校验、谱输出或求解路径缩短代码。

#### 验证结果

环境：MATLAB R2026a Update 3，Base MATLAB。

| 验证 | 结果 |
|---|---|
| 精简前后完整输出对照 | 44/44 组 `isequaln` 一致 |
| 传输线回归 | 18/18 通过 |
| 全仓库回归，含现有论文调用链 | 8/8 通过 |
| 默认入口实际计算与绘图 | 四个 `run_tl_*.m` 全部执行成功，主要数值输出有限 |
| Code Analyzer | 全仓库 39 个 MATLAB 文件，零问题 |
| 修改格式检查 | `git diff --check` 通过 |

44 组对照由 24 组 PWE/TMM/体 FFT/有限链 FDTD、16 组固定探针 FFT、4 组多通道 x–t FFT 构成。覆盖 SSPP、理想 CROW、有限隔直电容 CROW，非零损耗和互感，正弦与方波、奇偶时间网格、不同零填充、单/多探针和单/多 k。短路边界的修复另由新增回归检查，不要求错误路径与旧版一致。

四个入口使用各自默认参数执行，包含 FFT 入口完整的 81 个源中心波数、5 个探针、16 个周期，没有用快速网格替代默认配置。有限链与体模型的动态一致性回归最大相对误差约 `1.59e-5`，减半时间步后的误差按二阶趋势下降。

在仓库根目录可重新执行：

```matlab
validate_v31_suite(struct('runTransmission',true,'runPaperSmoke',true))
```

结论：本次精简在已覆盖的参数、边界和采样配置下保持数值结果，四个默认入口可正常运行。剩余可合并的片段多为短公式或不同物理状态的专用分支；继续拆分会增加间接调用，当前保留这些代码以便核对方程。上述检查验证代码和求解器的一致性，任意新参数仍须满足接口约束并进行网格收敛检查。

</details>

<details>
<summary>最初设计与验收方案（原 TRANSMISSION_LINE_IMPLEMENTATION_PLAN.md）</summary>

### 传输线时间调制电路 MATLAB 重构执行方案

> 编制日期：2026-08-31
> 当前状态：首版代码已于 2026-08-31 按本方案落盘；P1–P5、参数反演/选件接口和批量验证已实现。随后主 FFT 路径已改为逐 `k_c` 有限链高斯波包与固定 V 探针；本文原先把 x–t FFT 作为主路径的描述由本修订覆盖。实验参数反演仍须等待第 10 节所列实测数据。
> 根目录代码基线：提交 35756e9；正式实施前应重新记录实际提交号与工作树状态。
> 参考论文：B. Huang 等，Observation of full momentum bandgap in photonic time crystals，arXiv:2604.17408v1。

#### 1. 目标、范围与资料边界

目标是在 Transmission line 目录内建立一套面向实际微波传输线电路的 MATLAB 工具。它用含损耗、含寄生、可时间调制的传输线/离散 LC 网络方程替代根目录的麦克斯韦介质方程，同时保留根目录的职责划分：

- PWE 与时间 Floquet TMM 计算复准频率能带；
- FDTD 计算有限传输线上的电压、电流、电荷和磁链分布；
- FFT 从有限时空响应重建实准频率能带；
- 所有电路参数采用统一模型源，最终服务于实际 C、L、R、G、互感和端口参数的反演、选型与容差分析。

论文只作为实验平台参考。纳入范围的是 PCB 传输线、周期铜条、变容二极管、偏置/调制网络、并联谐振支路，以及论文明确写出的中心高斯波包激励与时空 Fourier 分析思路；不把论文关于扩展/完整动量带隙、无序鲁棒性、局域放大或应用前景作为本项目的研究目标或验收目标。论文没有公开具体扫描仪器、采样协议、复场/强度处理顺序或窗函数，也没有需要执行的指令。

上传的 19 页 PDF 多次引用 Methods，但文件本身不含 Methods 或补充材料。因此，论文数值只能作为初始参考，不能被描述为一套可直接制造的完整 BOM。外部 PDF 不复制进仓库。

#### 2. 根目录架构与传输线目标架构

根目录当前真实结构为四个入口、五个内核：

| 根目录职责 | 根目录文件 | Transmission line 对应文件 |
|---|---|---|
| PWE 入口 | run_pwe.m | run_tl_pwe.m |
| 时间 Fourier 数据 | pwe_fourier.m | tl_pwe_fourier.m |
| PWE 本征值 | pwe_bands.m | tl_pwe_bands.m |
| 时间 TMM 入口 | run_tmm.m | run_tl_tmm.m |
| 时间单周期矩阵 | tmm_bands.m | tl_tmm_bands.m |
| 有限样品场入口 | run_fdtd_field.m | run_tl_fdtd_field.m |
| 时域推进 | fdtd1d.m | tl_fdtd1d.m |
| FFT 能带入口 | run_fdtd_fft.m | run_tl_fdtd_fft.m |
| FFT 重建 | fdtd_gaussian_k_scan.m、fdtd_fft_bands.m | tl_fdtd_gaussian_k_scan.m、tl_fdtd_fft_bands.m；tl_xt_fft_bands.m 与 tl_bloch_fft_bands.m 作为不同协议的诊断工具 |

根目录与传输线目录的 field/FFT 入口都彼此独立，不读取前一个入口的工作区或 MAT 文件。传输线主 FFT 路径现与根目录的实验式语义一致：

- 对每个源中心 `k_c` 构造有限强度 FWHM 的复高斯电压波包，用瞬时单胞模态补全 Q/Φ 状态，推进完整有限链，只保留多个固定 V 探针的时间序列；
- `tl_xt_fft_bands` 保留为一次端口宽带激励的 signed x–t 诊断；`tl_bloch_fft_bands` 保留为无限周期体回归。二者不再定义日常主入口的横轴语义。

这既保持根目录的入口职责，又能直接对接未来逐单元时空测量。

#### 3. 物理模型

##### 3.1 麦克斯韦量与传输线量的对应

| 一维电磁量 | 传输线量 | 说明 |
|---|---|---|
| 电场 E | 节点电压 V | 主要电观测量 |
| 磁场 H | 支路电流 I | 与论文的局域磁场观测最接近 |
| 电位移 D | 电荷 Q=C V | 时间界面连续状态 |
| 磁感应 B | 磁链 Φ=L I | 时间界面连续状态 |
| 介电参数 ε | 并联电容 C 或 C′ | 可由变容管调制 |
| 磁导参数 μ | 串联电感 L 或 L′ | 包含铜条/耦合结构 |
| 电导损耗 | 并联漏导 G 或 G′ | 介质、偏置网络等损耗 |
| 磁/串联损耗 | 串联电阻 R 或 R′ | 铜损、电感 ESR 等 |

内部推进必须使用 Q/Φ，而不是直接推进 V/I。这样在理想时间突变处，自由电荷和外加冲击电压均不存在时，Q 与 Φ自然连续；V=Q/C 和 I=Φ/L 可以发生物理跃变。这对应根目录使用 D/B 而不是直接使用 E/H 的原则。

##### 3.2 含损耗、含时变参数的电报方程

连续传输线写成

\[
-\frac{\partial V}{\partial x}
=R'I+\frac{\partial \Phi}{\partial t},
\qquad
-\frac{\partial I}{\partial x}
=G'V+\frac{\partial Q}{\partial t},
\]

\[
\Phi=L'I,\qquad Q=C'V .
\]

当 C 随时间变化时，

\[
\frac{\partial Q}{\partial t}
=C'\frac{\partial V}{\partial t}
+\frac{\partial C'}{\partial t}V .
\]

因此不得把并联电流错误地写成只有 C′∂V/∂t；采用 Q 状态可自动保留泵浦项。若 L 随时间变化，同理必须保留 ∂(L′I)/∂t。

连续参数与每个数值/物理单元长度 Δx 的集中参数关系为

\[
L_s=L'\Delta x,\quad R_s=R'\Delta x,\quad
C_p=C'\Delta x,\quad G_p=G'\Delta x .
\]

代码必须明确 Δx 是“数值剖分长度”还是“真实单胞长度 a”。真实 LC 链的正弦型晶格色散是物理效应，不能在网格收敛中被错误消除。

##### 3.3 有限离散链的保守状态

对节点 n 和连接 n、n+1 的支路，基础更新方程为

\[
\dot q_n=i_{n-1/2}-i_{n+1/2}-G_pv_n-i_{0,n}+i_{\mathrm{src},n},
\]

\[
\dot\phi_{n+1/2}
=v_n-v_{n+1}-R_si_{n+1/2},
\]

\[
v_n=\frac{q_n}{C_{\mathrm{eff},n}(t)},\qquad
\boldsymbol\phi=\mathbf L_{\mathrm{series}}\boldsymbol i .
\]

第一版可用有效串联电感；第二版必须允许最近邻互感 S，使 Lseries 成为对称正定矩阵。有限链中预先分解该矩阵，避免每个时间步重复求逆。

##### 3.4 两种论文实验拓扑

SSPP 单元：

- 相邻铜条等效为串联/耦合电感网络；
- 每个节点通过过孔、变容二极管和滤波/偏置寄生形成时变并联电容；
- 最小状态为节点电荷 q 与串联支路磁链 φ。

拓扑依据为论文第 5 页及 Fig. 2a–c（PDF 第 12 页）。

CROW 单元：

- 在 SSPP 单元上增加并联谐振支路；
- 理想近似为并联 L0；
- 完整模型中 L0 与 200 pF 隔直电容串联；本项目另加入待标定的电感 ESR 以描述损耗，论文没有给出其数值。

拓扑依据为论文第 7 页及 Fig. 3a–c（PDF 第 13 页）。

完整 CROW 辅助状态可写为

\[
\dot\phi_{0,n}=v_n-R_0i_{0,n}-v_{b,n},\qquad
\dot q_{b,n}=i_{0,n},
\]

\[
i_{0,n}=\frac{\phi_{0,n}}{L_0},\qquad
v_{b,n}=\frac{q_{b,n}}{C_{\mathrm{block}}}.
\]

这样无需借用论文中未给出的有限隔直电容修正式。

论文只给出了 k=0 和 k=π/a 的频率锚点，没有给出下列完整色散。作为本方案的 provisional model，在无损、理想隔直、最近邻 LC 链以及互感符号按下式定义时，暂定静态解析基准为

\[
\omega_{\mathrm{SSPP}}^2(k)=
\frac{4\sin^2(ka/2)}
{C_0\,[L_s+2S\cos(ka)]},
\]

\[
\omega_{\mathrm{CROW}}^2(k)=
\frac{1}{L_0C_0}+\omega_{\mathrm{SSPP}}^2(k).
\]

在 k=π/a 处得到论文给出的 Ls−2S 组合。必须检查 Ls>2|S|，确保电感矩阵正定。有限 Cblock、更多互感、端口和寄生由完整状态模型求解，不强行套用上述简式。

##### 3.5 变容二极管与调制波形

初始线性模型采用外部规定的正周期电容：

\[
C_{\mathrm{eff}}(t)=C_0+\Delta C\cos(2\pi f_mt+\varphi).
\]

进入器件标定阶段后改为

\[
C_{\mathrm{eff}}(t)
=C_{\mathrm{par}}
+C_{\mathrm{var}}\!\left[
V_{\mathrm{DC}}+
V_m|H_{\mathrm{BF}}(f_m)|
\cos(2\pi f_mt+\varphi+\angle H_{\mathrm{BF}})
\right],
\]

并由实测 C–V 表、封装寄生和调制链频响生成一个周期的数值波形及其谐波。PWE/TMM/FDTD 使用同一波形回调。

第一阶段只处理“由泵浦预先规定、与信号幅值无关”的线性时变电容。信号引起的变容管非线性、自泵浦耗尽和饱和属于后续非线性扩展，不能与线性 Floquet 能带混用。

#### 4. 论文实验参数的可追踪种子

代码内部一律保存 SI 值；MHz 文本被解释为普通频率 f，角频率必须显式转换为 Ω=2πf。论文虽使用 Ω/ω 符号，却在正文和图中用 MHz 标注，不能省略 2π。下表页码同时对应该 PDF 的页码和页面印刷号。

| 参数 | SSPP 初值 | CROW 初值 | 来源位置 | status/备注 |
|---|---:|---:|---|---|
| 论文标记的铜条间距 w | 4 mm | 12 mm | 第 5、7 页 | paper-given；不能直接当作 a |
| 直流偏置 | 14 V | 10.8 V | 第 5、7 页 | paper-given |
| 偏置点变容值 Cvar | 12 pF | 17 pF | 第 5、7 页 | paper-given |
| 有效静态电容 C0 | 19.8 pF | 27.8 pF | 第 5、7 页 | paper-given/effective |
| 调制幅值 ΔC | 2.38 pF | 5 pF | 第 5、8 页 | paper-given |
| 相对调制深度 ΔC/C0 | 0.1202 | 0.1799 | 由上两行计算 | paper-derived |
| 调制频率 fm | 575/675/725 MHz | 700 MHz | 第 5–6、8 页 | paper-given |
| 并联电感 L0 | 无 | 9.2 nH | 第 7 页 | paper-given |
| L0 支路隔直电容 | 无 | 200 pF | 第 7 页 | paper-given |
| 静态频率锚点 | fr0=371 MHz | fcol=315 MHz | 第 5、8 页 | paper-given |
| 耦合电感参考 | 未给 | Ls≈165 nH | 第 8 页定义及 Fig. 3e（第 13 页） | paper-derived/reference；非样品 BOM |
| 论文定义的 Q0 | 不使用 | 20.7 | Fig. 3e（第 13 页） | paper-given/reference；非常规损耗 Q |

论文把 C0 称为包含变容管、滤波网络影响和放大器输出电阻影响的“有效电容”。因此 C0−Cvar 不能未经标定就解释成一只实际并联电容，C0 也不能替代器件级 C–V/阻抗模型。

由 SSPP 的 C0 和 fr0 可得到

\[
L_s-2S=
\frac{4}{(2\pi f_{r0})^2C_0}
\approx37.18\ {\rm nH}.
\]

这只确定一个组合参数，不能分别确定 Ls 与 S。CROW 的 L0=9.2 nH、C0=27.8 pF 给出 fcol≈314.7 MHz，可作为单位和公式的首个回归。

以下量在上传 PDF 中缺失，必须标为待标定，禁止赋予看似精确的默认值：

- 晶格常数 a；论文没有明确说明 a=w；
- SSPP 的 Ls、S，CROW 样品的实际 Ls、S，以及更远邻互感；
- 铜损、变容管 ESR、电感 ESR、并联漏导和偏置网络损耗；
- 源阻抗、负载阻抗、端口耦合和探针传递函数；
- 变容管型号、C–V/ESR 曲线、封装寄生和所需泵浦电压；
- BF、放大器、隔直/偏置网络的完整参数与相位延迟；
- FR4 厚度、介电常数、损耗角正切、铜厚和完整几何；
- 样品确切单元数、总长度和照片中各单元接口的用途；
- 激励中心频率、带宽、绝对幅值、测量仪器链、采样率和空间扫描细节；
- 泵浦电压幅值、沿各单元的调制幅相与空间同步性。

论文定义 Q=ωcol C0 Z0，其中 Z0 指自由空间阻抗。它不是由串联电阻得到的常规谐振器品质因数，不能用于反推 R，也不能把该 Z0 当作实验端口的 50 Ω。

#### 5. 统一约定与模型接口

##### 5.1 数学与单位约定

- 内部单位：H、F、Ω、S、m、s、rad/s；
- 相位：exp(ikx−iωt)；
- Floquet 乘子：λ=exp(−iωT)，ω=i log(λ)/T；
- 时间第一 Floquet 区：Re(ω)/Ω∈[−1/2,1/2)；
- 空间第一布里渊区：ka∈[−π,π)；
- Im(ω)>0 表示净增长，Im(ω)<0 表示净衰减；
- 图上同时给出工程单位 MHz 和无量纲 ω/Ω、ka/π；
- 所有输入字段名带物理含义，禁止用同一字段混放 Hz 与 rad/s。

##### 5.2 单一参数源

tl_build_model.m 是四条流水线唯一的电路参数源。建议返回：

~~~text
model.kind                              % 'sspp' 或 'crow'
model.cell.a
model.series.Ls, Rs, mutualS
model.shunt.C0, Gp, Cpar
model.resonator.L0, R0, Cblock
model.bulk                              % 严格周期单胞，供 PWE/TMM/Bloch
model.finite                            % 每单元容差、无序、泵浦误差和端口
model.modulation.fmHz, OmegaRadPerSec
model.modulation.bulkFcn(t)
model.modulation.finiteFcn(cellIndex,t)
model.ports.Zsource, Zload
model.provenance.<parameter>            % value/source/page/status/uncertainty
model.derived                           % fcol、边界频率、Zref、稳定性上界等
~~~

来源状态固定为 paper-given、paper-derived、figure-estimate、datasheet、measured、fit 或 assumption。论文未报告的不确定度必须写成 unknown/not-reported，禁止伪造数值。任何 assumption 必须由入口脚本显式开启；不允许核心函数静默补齐缺失硬件参数。builder 返回不可变的配置快照；拟合与选型函数只通过显式 overrides 重新调用 builder，不能旁路这一参数源。

##### 5.3 公共 API 与结果形状

实施前冻结以下调用关系：

~~~matlab
model     = tl_build_model(physicalCfg);
fourier   = tl_pwe_fourier(model,pweCfg);
pwe       = tl_pwe_bands(fourier,model,kScan,pweCfg);
tmm       = tl_tmm_bands(model,kScan,tmmCfg);
field     = tl_fdtd1d(model,fdtdCfg);
scan      = tl_fdtd_gaussian_k_scan(model,scanCfg);
fftBands  = tl_fdtd_fft_bands(scan.probeSignals,scan.time,scan.k,fftCfg);
xTBands   = tl_xt_fft_bands(observation,referenceObservation,xtCfg);
bulkBands = tl_bloch_fft_bands(model,kScan,blochCfg);
~~~

- kScan 一律为 1×Nk；复频和模态权重一律为 Nmode×Nk；原始本征矢另带 harmonic/state 维；
- PWE/TMM 必须返回 k、omegaRaw、omegaFolded、omegaSelected、selectedRawIndices、replicaOrder、selectionConfidence、模式条件数和配置快照；
- FDTD 必须显式区分节点与支路的 Yee 错位：

~~~text
field.node.x, field.node.t, field.node.V, field.node.Q
field.branch.x, field.branch.tHalf
field.branch.IHalf, field.branch.PhiHalf
field.branch.IAtNodeTime          % 采用文档化中心化后才允许返回
~~~

- observation 是一个带 data、x、t、cellIndex、channelId、channelOffset 和 observableName 的结构，禁止把节点坐标/整数时间与支路坐标/半时间数据混传；
- referenceObservation 来自同一源和端口、关闭调制或移除周期负载的独立参考运行，用于构造 source-support mask；FFT 内核不得隐式调用 PWE/TMM 生成掩码。

#### 6. 目标文件结构

~~~text
Transmission line/
├── TRANSMISSION_LINE_IMPLEMENTATION_PLAN.md   # 本阶段交付
├── README.md                                  # 后续：模型、单位、入口和限制
├── tl_build_model.m                           # 统一电路与来源追踪
├── run_tl_pwe.m
├── tl_pwe_fourier.m
├── tl_pwe_bands.m
├── run_tl_tmm.m
├── tl_tmm_bands.m
├── run_tl_fdtd_field.m
├── tl_fdtd1d.m
├── run_tl_fdtd_fft.m
├── tl_fdtd_gaussian_k_scan.m                  # 主：有限链逐 k_c 高斯波包
├── tl_fdtd_fft_bands.m                        # 主：固定 V 探针时间 FFT
├── tl_xt_fft_bands.m                          # 辅：端口宽带 x–t FFT
├── tl_bloch_fft_bands.m                       # 辅：逐 k 无限周期体 FFT
├── tl_fit_parameters.m                        # 静态/损耗/动态参数反演
├── tl_select_components.m                     # 标称值、寄生与容差回算
└── validate_tl_suite.m                        # Base MATLAB 一键验收
~~~

文件保持扁平，全部加 tl_ 前缀，避免 MATLAB 路径上与根目录同名函数相互遮蔽。从 Transmission line 目录运行，不使用隐藏 addpath、startup 或根目录数值内核依赖。生成的 MAT、FIG、PNG 和拟合中间结果只写入已忽略的 output/。

#### 7. 各数值模块实施要求

##### 7.1 PWE

将每个 Bloch 波数下的保守状态写成

\[
\dot{\boldsymbol s}=\mathbf A(k,t)\boldsymbol s .
\]

采用

\[
\mathbf A(k,t)=\sum_p\mathbf A_p(k)e^{-ip\Omega t},\qquad
\boldsymbol s(t)=e^{-i\omega t}\sum_m\boldsymbol s_m e^{-im\Omega t},
\]

建立

\[
\sum_n\left[
i\mathbf A_{m-n}(k)-m\Omega\delta_{mn}\mathbf I
\right]\boldsymbol s_n
=\omega\boldsymbol s_m
\]

的 block-Toeplitz Floquet 本征问题。实施要点：

1. tl_pwe_fourier 只在无重复端点网格上采样与 k 无关的 1/C、1/L、损耗和谐振器周期系数，覆盖场截断所需的全部差阶 [−2M,2M]；tl_pwe_bands 再用单胞 incidence/Bloch 矩阵为每个 k 组装 Ap(k)。Fourier 层不得在没有 kScan 的情况下暗中采样完整 A(k,t)。
2. 保留 Nt≥4M+1 的最低检查；方波/实测尖锐波形必须同时对 M 和 Nt 加密。
3. R/G 会使问题非 Hermitian；不得照搬根 PWE 对无损 ε 卷积矩阵的 Hermitian 正定结论。应改为检查 C、L 正值、R/G 非负和电感矩阵正定。
4. SSPP、理想 CROW、有限 Cblock CROW 的状态维数不同，不能硬编码“每个 k 只有两条带”。保留 raw 谱、折叠谱、中心谐波权重和 V/I 可观测权重。
5. 无损普通点可用模态重叠追踪；含 R/G 的非 Hermitian 问题使用左右本征矢的双正交重叠、频率邻近和 invariant-subspace 共同追踪，并输出条件数。简并或 exceptional point 处允许分支身份未定义，禁止强行连续编号。
6. 零频环流或端口暗模保留在 raw 输出中，但不伪装成可观测电压带。去除 Floquet 副本后另返回 omegaSelected、selectedRawIndices、replicaOrder 和 selectionConfidence，供入口绘图及与有限维 TMM 公平比较。
7. 输出还包含 k、omegaRaw、omegaFolded、左右本征矢、中心谐波/V/I 权重、截断/采样元数据和完整模型快照。

##### 7.2 时间 Floquet TMM

这里的 TMM 是“固定 Bloch k 的时间单周期状态转移矩阵”，不是工程上沿空间级联的 ABCD 矩阵。

1. 对方波或分段常数电容，在每层构造 Aj(k)，计算 Pj=expm(Aj Δtj)。
2. 单周期矩阵按真实时间顺序左乘，U=PN…P2P1；Q/Φ 状态跨时间界面无需额外跃迁矩阵。
3. 对正弦或实测 C(t)，用中点分层，并把时间切片数加倍直至复准频率收敛。
4. 由 eig(U) 得 λ，再用 ω=i log(λ)/T 折叠；强增长/衰减时同时监控 U 的条件数和乘子动态范围。
5. 含 R/G 时不假定 det(U)=1，也不强制增长/衰减共轭。无调制且无损时检查能量守恒；有调制且无损时检查辛/体积结构、乘子互易性以及 ΔE=Wpump；一般情况使用完整源—泵浦—损耗—端口能量账本。
6. 跨 k 使用与 PWE 一致的左右模态/子空间匹配；若只把每个 k 当作无序本征值集合，也必须在输出中声明，不得伪造分支编号。
7. 输出 k、U、lambda、omegaRaw、omegaFolded、本征矢、条件数、切片收敛信息与输入快照。

TMM 先于 PWE 完成，作为任意周期波形离散化与 PWE 截断收敛的独立基准。

##### 7.3 有限链 FDTD

tl_fdtd1d 在真实离散 LC 链上推进 q/φ，并恢复 V/I：

1. 无损 SSPP 是最小可验证内核；随后依次加入 Rs/Gp、互感 S、CROW 的 L0/R0、有限 Cblock 和端口。
2. 电感/电阻损耗采用中心或梯形处理，避免显式欧拉产生伪增长；泵浦切换必须落在整数时间节点。
3. 稳定性由完整电路最大本征频率控制，包括整个泵浦周期的最小 C、完整互感矩阵、Cblock 和寄生高频极点。无损 staggered/leapfrog 基准强制 dt·ωmax≤1.8（严格稳定边界为 2）并用 dt/2、dt/4 验证；若改用其他积分器，必须先登记其离散放大矩阵和稳定域。物理 Floquet 增长不能被误判为数值不稳定；未来若调制 L，还要单独规定 L 界面与半时间格的对齐。
4. 边界支持 matched、periodic、open、short；实验主算例显式给出 Thevenin/Norton 源、源内阻和负载，不把根目录 sponge 当成 50 Ω 端接。
5. 支持复高斯窄带波包、宽带脉冲和可移动单元源；源位置、调制启动相位和端口参考面进入结果元数据。
6. 按 5.3 节的 node/branch 两套坐标和时间格记录 V、I、Q、Φ、空间 ROI、探针、能量、累计 R/G 耗散、泵浦做功、源功和端口流出功；历史数组可用 single，内部推进保持 double。
7. 电流 I 是论文磁场 Hz 的首选电路代理；电压 V 是电场代理。代理关系必须标注，不能声称等于 PCB 全波场。

##### 7.4 FFT 能带

主路径由 run_tl_fdtd_fft 独立创建有限链扫描与 FFT 配置：

~~~matlab
scan = tl_fdtd_gaussian_k_scan(model,scanCfg);
fftBands = tl_fdtd_fft_bands( ...
    scan.probeSignals,scan.time,scan.k,fftCfg);
~~~

每列都必须来自一次完整有限链 Q/Φ FDTD；不得用单胞 Bloch 状态的逐 k 推进替代。`k_c` 只是有限谱宽源的中心，不是每个场分量的精确本征波数。

要求：

1. 默认对有符号复 I 或 V 先做变换，再取功率。直接对 |I|² 变换会引入 DC 和二倍频；论文图注 FFT(|Hz|²) 的处理顺序不明确，因此只作为可选对照，不能作为默认科学路径。
2. 时间门使用 `[start,end)` 无重复端点并覆盖至少两个整数调制周期；使用周期型时间 Hann 窗，并返回 coherent gain、energy gain、ENBW 和原生 bin 间隔。
3. 抗混叠检查先于折叠：recordEvery·dt 的 Nyquist 频率必须覆盖全部保留载频/Floquet 边带，时间窗必须与 T 可公度。Floquet 折叠不能挽救采样阶段已经发生的混叠。
4. 先保留完整物理频率 raw 谱，再在未移位整数 DFT bin 上把相差整数倍 Ω 的功率显式累加到 Re(ω)/Ω∈[−1/2,1/2)，不能只重排一个频率副本。
5. 多个固定 V 探针先分别取功率再非相干相加；这可降低节点漏支，但不能把不同位置的相位信息伪装成相干测量。
6. 零填充只细化显示网格，不计入真实分辨率。返回未归一化折叠/raw 功率、`rawColumnPower`、`activeKMask`、全局归一化和逐列显示谱。
7. 与 PWE/TMM 的验证只能在独立选峰后进行，不能用理论目标反选最近 FFT bin。主图只验收 Re(ω)；有限链响应还受传播流出、边界、拍频和多模混合影响，任何谱线宽都不解释为 Im(ω)。
8. 必须记录并收敛检查强度 FWHM、探针位置、链长/边界距离、dt 与分析周期数；横轴标成 Gaussian source centre `k_c`。

辅助 `tl_xt_fft_bands` 仍按其独立 reference/source-support 契约处理端口宽带 x–t 数据；`tl_bloch_fft_bands` 仍对每个 k 推进无限周期单胞。两者只用于协议诊断与误差拆分。

##### 7.5 参数反演与实际元件选型

tl_fit_parameters.m 只用 Base MATLAB，可用对数参数化加 fminsearch 保证 L/C/R/G 为允许值。按可辨识性分阶段拟合：

1. 静态无损种子：fcol 固定 L0C0；布里渊区边界固定 Ls−2S；完整色散曲率分离 Ls 与 S。
2. 阻抗分离：仅有色散通常只能确定 LC 组合；必须加入单元输入阻抗、V/I 比或端口 S 参数才能分别确定 L 与 C。
3. 损耗分离：用静态传播衰减、谐振线宽和时域衰减联合拟合 Rs、Gp、变容管 ESR 与电感 ESR；只凭论文定义的 Q 不反演电阻。
4. 动态标定：用 C–V 数据和 BF 传递函数先生成 Ceff(t)，再用边带幅相或时域测量校正 ΔC、相位和高次谐波。
5. 端口/寄生：最后拟合源/负载、焊盘、过孔、隔直电容和探针响应，避免端口效应污染体参数。

tl_select_components.m 输出 target、nearest available、tolerance、ESR/Q、SRF、封装寄生和来源。器件筛选至少检查：

- 全泵浦周期内 Ceff>0，变容管始终满足允许偏置与反向电压；
- 电感与电容的自谐振频率高于所有纳入模型的载频与 Floquet 边带；
- 标称值与容差回算后仍满足目标静态色散、阻抗和调制深度；
- 源、负载与偏置网络不会在工作带内形成未建模强谐振；
- 固定随机种子的容差/寄生 Monte Carlo 报告 5%、50%、95% 分位，不只报告一个最佳样品。

#### 8. 分阶段实施与阶段出口

| 阶段 | 主要工作 | 阶段出口 |
|---|---|---|
| P0 基线冻结 | 记录提交、路径、MATLAB 版本；建立参数来源表 | 无代码歧义，论文值与缺失值分级完成 |
| P1 统一模型 | 推导 SSPP/CROW 状态矩阵；实现 tl_build_model | 静态解析锚点和单位审计通过 |
| P2 TMM | 实现方波精确层与正弦/实测波形切片 | 常参数解析解、界面连续和切片收敛通过 |
| P3 PWE | Fourier 差阶、block-Toeplitz、本征筛选 | 与收敛 TMM 的复频交叉通过 |
| P4 FDTD | 无损链→损耗→互感→CROW→真实端口 | 能量/耗散闭合、dt/链长/边界收敛通过 |
| P5 FFT | 专用宽带 FDTD、x–t FFT、Bloch 辅助模式 | ridge 与 PWE/TMM 在分辨率内一致 |
| P6 参数反演 | 导入实测 C–V、S 参数、静态色散与衰减 | 输出带置信范围的 R/L/C/G/S |
| P7 器件落地 | 标称值选择、寄生、容差和泵浦约束 | 形成可采购候选表与回算报告 |
| P8 文档验收 | 四入口、README、validate_tl_suite、Code Analyzer | R2026a 全通过；R2020a 状态如实记录 |

依赖顺序为 P0→P1→P2→P3→P4→P5→P6→P7→P8。没有静态实测数据时，P1–P5 只能完成合成解析基准、37.18 nH/314.7 MHz 两个可识别论文锚点，以及显式 assumption 模型的求解器验证；不能称为完整论文参数验证，更不能宣称已经确定实际电路 R/L/C 值。

#### 9. 预注册验收标准

##### 9.1 路径、依赖与数据

- 从 Transmission line 目录运行四个入口；which 解析到本目录 tl_* 文件；
- MATLAB R2020a+、仅 Base MATLAB；本机 R2026a 实跑，未实测版本不得写成已通过；
- 无 addpath/startup、无根目录内核运行时依赖、无隐藏缓存；
- 非法零/负/NaN/Inf 元件、非正定互感矩阵、Hz/rad·s⁻¹ 混用、未对齐时间界面一律报错；
- 每个物理参数具有来源位置、单位、固定 status 和不确定度；论文未报告的不确定度明确写 unknown/not-reported；
- 从本目录执行 matlab -batch "validate_tl_suite"；任一断言失败必须使 batch 非零退出；
- 配置与结果保存不可变快照；生成物只进入 output/，外部 PDF 和原始测量数据默认不入库，只登记路径与校验和。

##### 9.2 解析与求解器交叉

- 每个 benchmark 预先登记正的 ωscale、Qscale、Φscale、可观测权重阈值、简并点处理和比较模式集合，禁止用待比较理论曲线事后筛选模式；
- 常参数无损连续线恢复 vp=1/√(L′C′)、Zc=√(L′/C′)；无互感 SSPP 恢复离散 LC 解析色散，理想 CROW 恢复中心频率公式；
- 频率误差统一用 |Δω|/ωscale，避免 k=0/零模的相对误差零分母；TMM 常参数误差不高于 10⁻¹⁰，PWE 常系数误差不高于 10⁻⁸；
- 时间界面分别计算

\[
e_Q=\frac{\|Q^+-Q^-\|_2}
{\max(\|Q^-\|_2,Q_{\mathrm{floor}})},\qquad
e_\Phi=\frac{\|\Phi^+-\Phi^-\|_2}
{\max(\|\Phi^-\|_2,\Phi_{\mathrm{floor}})},
\]

  其中 floor 由预注册全局尺度给出；两者均不高于 10⁻¹⁰；
- 被动、无泵浦、R/G≥0 时要求 max Im(ω)/ωscale≤10⁻¹⁰；
- PWE–TMM 比较先按中心谐波/V/I 权重形成模式集合，再用双正交模态或 invariant-subspace 做一一匹配；简并点比较子空间/集合距离，不强制分支标签；
- Re(ω) 使用 minℓ|ΔRe(ω)+ℓΩ|/Ω 的循环距离，Im(ω) 使用 |ΔIm(ω)|/Ω 的普通绝对距离。截断/切片收敛后，两者分别满足中位数≤0.01、最大值≤0.05。

##### 9.3 FDTD、端口与能量

- dt、dt/2、dt/4 使用同一物理网络、源、ROI 和共同记录时刻。复探针及场图在共同 ROI 上用 \(\|u-u_{\rm ref}\|_2/\max(\|u_{\rm ref}\|_2,u_{\rm floor})\) 比较，误差≤1%，且第二次加密误差至少下降；活跃频点的绝对相位误差≤0.01 rad，不使用“相位相对误差”；
- 封闭 periodic/open/short、无源、无调制、无损基准要求 \(|\mathcal E(t)-\mathcal E(0)|/\max(\mathcal E(0),\mathcal E_{\rm floor})\le0.1\%\)；
- 一般算例统一核对

\[
\Delta\mathcal E=W_{\mathrm{source}}+W_{\mathrm{pump}}
-D_{R/G}-W_{\mathrm{ports}},
\]

  残差除以各能量项绝对值之和与 \(\mathcal E_{\rm floor}\) 的较大者后不高于 1%。matched 端口的流出能量必须计入；Wpump 由保守状态和参数变化/界面功计算，用于捕获遗漏的 \(\dot C V\) 项；
- 合成均匀线在预注册通带、入射参考高于噪声阈值时，以端口方向波分解定义 Γ=reflected/incident，并要求 20log10|Γ|<−40 dB；实际周期线只报告频率依赖反射，不把全带 −40 dB 当作要求；
- 改变链长、记录 ROI、源位置和端口距离后，体模观测量在预注册的窗口不确定度内稳定。

##### 9.4 FFT 与理论

- raw signed-k 谱、折叠谱、源支持掩码和未归一化功率全部保留；
- source-support mask 必须由同源同端口的独立无调制/无周期负载参考产生；参考低于预注册阈值的 bin 不归一化、不提 ridge；
- 设记录窗长度 Tobs、空间 ROI 长度 LROI，使用实际窗口返回的 ENBWt 与 ENBWx：

\[
\Delta\omega_{\mathrm{eff}}
=\mathrm{ENBW}_t\frac{2\pi}{T_{\mathrm{obs}}}
+|v_g|\,\mathrm{ENBW}_x\frac{2\pi}{L_{\mathrm{ROI}}}.
\]

  其中 vg 使用预注册的保守群速度上界。Bloch 逐 k 模式不含第二项。Bloch ridge 循环误差不超过时间有效分辨率；有限链 ridge 不超过 Δωeff，最大不超过 2Δωeff；
- 至少比较两种链长、两种记录时间、两种 ROI 和两个源位置；两次配置在公共支持区的 ridge 差不得超过两者 Δωeff 之和，并据此区分端口/Fabry–Pérot 峰与体带；
- zero padding 不参与上述门槛；
- FFT 线宽不作为 Im(ω) 验收。只有 Bloch 固定 k/单模投影且 |γref|Tfit≥2 时比较增长率，门槛为 max(0.05|γref|,1/Tfit)；近零增长只报告绝对误差。有限链增长始终标为观测净增长；
- 声明扫描区内若发生浮点溢出，该配置验收失败。必须缩短窗口、采用稳定缩放/QR 或明确收窄并重新验证范围；不得删除溢出样本后仍宣布整区通过。

##### 9.5 实际参数与器件

- 论文 SSPP 种子回算 Ls−2S≈37.18 nH；
- 论文 CROW 种子回算 fcol≈314.7 MHz；
- 拟合使用加权训练数据并保留独立验证数据；静态色散验证 RMS 门槛预注册为 max(1%, 实验有效分辨率)，同时报告残差结构，禁止靠增加不可辨识寄生在训练集硬凑 1%；
- 最终参数表同时列 target、fit confidence、selected part、tolerance、parasitic 和数据来源；
- 容差扫描固定随机种子，至少 1000 个样本并检查分位数随样本数稳定，报告带边、净增长、特性阻抗和最大器件电压/电流的 5%、50%、95% 分位区间；
- 若缺少 C–V、S 参数或损耗测量，结果只能标为 simulation seed，不能标为 experimental component value。

#### 10. 需要用户/实验侧提供的数据

在进入 P6 前，建议按优先级收集：

1. PCB 单胞完整尺寸、层叠、材料、铜厚、过孔和准确晶格常数 a；
2. 变容二极管型号及工作频率下的 C(V)、ESR(V)、封装寄生；
3. 电感、隔直电容和滤波网络的阻抗/S 参数、Q 与 SRF；
4. 未调制有限链或单胞的复 S11/S21，最好包含多个长度；
5. 静态逐单元复电压或电流场，用于提取 signed k 和衰减；
6. 泵浦在每个单元的幅值、相位、上升沿和空间同步误差；
7. 源、负载、连接器、探针和仪器的参考面/阻抗；
8. 动态调制下的原始复时空数据，而不仅是与论文图类似的强度图。

若只能先得到部分数据，拟合顺序保持不变，并冻结不可辨识参数；禁止让优化器用一个未测寄生去补偿另一个未测寄生。

#### 11. 主要风险与控制

| 风险 | 后果 | 控制 |
|---|---|---|
| 把 ε/μ 简单替换为 C/L | 漏掉 R/G、寄生和 \dot C V | 以 q/φ 重推全部状态矩阵 |
| 把 w 当成 a | k 轴与电感反演错误 | a 保持必填待测字段 |
| 把论文 Q 当损耗品质因数 | 得到虚假 R | R 只由衰减/线宽/阻抗标定 |
| 只拟合色散 | L/C、R/G 不可辨识 | 联合阻抗、衰减和 V/I 数据 |
| 对电流强度 I² 直接 FFT | 产生 DC/二倍频伪带 | 默认先变换复 I/V，再取功率 |
| 忽略有限 Cblock | CROW 多出未建模极点 | 使用辅助状态直接建模 |
| 互感符号或矩阵非正定 | 非物理伪增长 | 正定审计与静态解析回归 |
| 把真实晶格色散当数值误差 | 错误“网格收敛” | 分开物理单胞与数值子划分 |
| 端口/有限长度峰当体带 | FFT ridge 偏离 | 链长、ROI、端口、Bloch 基准收敛 |
| 强泵浦数值溢出 | FFT 伪影或丢失衰减支 | 缩短窗、记录缩放、用 TMM/PWE 求复频 |
| 变容管非线性/泵浦耗尽 | 线性模型失效 | 先限定小信号；另立非线性阶段 |
| 论文缺少 Methods | 无法唯一复现 BOM | 所有缺失值显式标定，不作论文复现声明 |

#### 12. 完成定义

以下条件全部满足，才认为“从麦克斯韦模板重构为实验传输线仿真”完成：

1. 四个入口均从 Transmission line 目录独立运行；所有物理电路参数只来自 tl_build_model，扫描、离散、源、ROI、窗口和绘图参数由各入口显式建立 solver config；
2. SSPP 与 CROW 的理想、损耗、互感和有限隔直电容模型都有明确状态方程；
3. PWE、TMM、Bloch FFT、有限链 FDTD/x–t FFT 的交叉验收通过；
4. FDTD 输出电路 V/I，并通过探针/全波校准映射到实验可测量；I 只作为 Hz 的电路代理，同时记录真实端口、源和调制元数据；
5. 实测 C–V、S 参数和衰减数据进入分级反演，输出带不确定度的 R/L/C/G/S；
6. 候选实际器件通过 SRF、Q/ESR、偏置、泵浦幅值、容差和寄生回算；
7. validate_tl_suite 非零失败时 MATLAB batch 返回失败，README 如实记录适用范围和未验证项；
8. 不把论文研究结论当验收目标，不把 simulation seed 误称为实际电路值。

建议正式编码从 P1 的 tl_build_model 与静态 SSPP/CROW 解析回归开始，再依次完成 TMM、PWE、FDTD 和 FFT；不要从绘图或论文动态图反向拼装参数。

</details>
