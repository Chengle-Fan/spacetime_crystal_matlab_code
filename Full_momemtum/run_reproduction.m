%RUN_REPRODUCTION Reproduce the computable panels of Figs. 2 and 3.
% 数值求解器复用 ../Transmission line（包含 private/tl_internal.m）。
% 论文物理参数集中在 reproduce_figures_2_3.m 前部的 paper_snapshot。

clear; clc; close all;

%% 计算内容与输出
options = struct();
options.quick = false;           % true 使用较疏的默认网格
options.runFields = true;        % 有限链场图
options.runPhaseMap = true;      % CROW Q-kappa 相图
options.runFftBands = true;       % 有限链波包/探针 FFT
options.saveOutputs = true;      % PNG 和 MAT 写入 outputs/
options.outputDirectory = [];    % [] 使用本目录 outputs/
options.imageResolution = 220;   % PNG 分辨率，dpi

%% 数值网格：[] 随 quick 选择预设，填数值可直接覆盖
options.kCount = [];             % 理论能带波数点数：完整 121 / 快速 61
options.pweOrder = [];           % PWE 时间谐波截断：5 / 4
options.pweSamples = [];         % Fourier 周期采样：256 / 128
options.tmmSlices = [];          % TMM 时间切片：256 / 128
options.phaseCount = [];         % 相图两参数轴的点数：21 / 11
options.phaseKCount = [];        % 相图波数点数：31 / 21
options.stepsPerPeriod = [];     % FDTD 每调制周期步数：128 / 64
options.recordEvery = [];        % 场图记录间隔：默认每 2 步

%% FFT 波包、探针与显示
options.fftKCount = [];          % 源中心波数点数：61 / 21
options.fftAnalysisPeriodCount = []; % 分析周期数：12 / 6，至少 2
options.fftCellCount = [];       % 链长：160 / 128
options.fftPulseIntensityFwhmCells = 14; % |V|^2 的 FWHM，单元数
options.fftProbeOffsets = [-6 -3 0 3 6]; % 相对链中心的固定探针偏移
options.fftZeroPaddingFactor = 4;
options.fftDynamicRangeDb = 60;
options.fftInitialTailTolerance = 1e-4;
options.fftZeroKPropagationDirection = 1; % k_c=0 时：+1 / -1

results = reproduce_figures_2_3(options);
