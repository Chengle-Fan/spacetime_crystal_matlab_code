function result = run_tl(mode,physicalCfg,simCfg)
%RUN_TL Configure, run and plot a transmission-line simulation.
%
%   result = run_tl('pwe')        % also: tmm, fdtd_field, fdtd_fft
%   result = run_tl('pwe',struct('Ls',40e-9,'C0',20e-12))
%   result = run_tl('fdtd_fft',struct('cellCount',256), ...
%       struct('kaOverPi',linspace(0,1,41),'simulationPeriods',12))
%
% 直接修改下方“参数设置区”，或用第二、第三个参数分别覆盖物理和仿真设置。
% 所有物理量使用 SI；时间窗口用调制周期 T 表示，波数用 ka/pi 表示。
% [] 表示采用模型默认值，或在建模后自动计算（见各字段注释）。
% result 返回 model、physicalCfg、simCfg，以及当前模式的结果和实际配置：
%   pwe: pweBands/fourier/pweCfg/kScan; tmm: tmmBands/tmmCfg/kScan;
%   fdtd_field: field/fdtdCfg; fdtd_fft: fftBands/scanResult/scanCfg/fftCfg/kScan.
% 默认执行 PWE。已有工作区变量和图窗均保留；showFigures=false 可只计算。

if nargin < 1, mode = 'pwe'; end
if nargin < 2, physicalCfg = struct(); end
if nargin < 3, simCfg = struct(); end
mode = tl_internal('option','text',struct('mode',mode),'mode','pwe', ...
    {'pwe','tmm','fdtd_field','fdtd_fft'});

%% ==================== 参数设置区：物理电路 ====================
% 下面的 [] 可直接改成实际设计值；保留 [] 时随 topology 采用原示例值。
physical.topology = 'sspp';       % 'sspp' 或 'crow'
physical.allowAssumptions = true; % 允许尚未填写的参数使用示例值
physical.a = [];                 % m，晶格常数：SSPP 4e-3 / CROW 12e-3
physical.Ls = [];                % H，串联电感：SSPP 约 37.18e-9 / CROW 165e-9
physical.mutualS = [];           % H，相邻互感，默认 0；要求 Ls > 2*abs(mutualS)
physical.Rs = [];                % ohm，串联电阻，默认 0
physical.C0 = [];                % F，名义节点电容：19.8e-12 / 27.8e-12
physical.Cpar = [];              % F，额外并联寄生电容，默认 0
physical.deltaC = [];            % F，调制幅值：2.38e-12 / 5e-12；设 0 关闭调制
physical.Gp = [];                % S，并联电导，默认 0
physical.L0 = [];                % H，CROW 谐振支路电感，默认 9.2e-9
physical.R0 = [];                % ohm，CROW 谐振支路电阻，默认 0
physical.Cblock = [];            % F，CROW 隔直电容，默认 200e-12；Inf 为理想极限
physical.fmHz = [];              % Hz，调制频率：SSPP 675e6 / CROW 700e6
physical.modulationType = 'sinusoidal'; % 'sinusoidal' 或 'square'
physical.modulationPhase = 0;    % rad，全局调制初相位
physical.dutyCycle = 0.5;        % 方波占空比，0 < dutyCycle < 1
physical.phaseByCell = 0;        % rad，逐单元附加相位：标量或 cellCount 元向量
physical.amplitudeScaleByCell = 1; % 逐单元调制幅值倍率：标量或 cellCount 元向量
physical.Zsource = [];           % ohm，源端阻抗，默认 50
physical.Zload = [];             % ohm，负载阻抗，默认 50
physical.cellCount = [];         % 有限链单元数；[]：FFT 模式 192，其他模式 64
physical.provenance = struct();  % 可选参数来源记录，不参与数值计算

%% ==================== 参数设置区：仿真与显示 ====================
simulation.showFigures = true;  % false：只计算并返回数据
switch mode
    case 'pwe'
        simulation.kaOverPi = linspace(-1,1,181); % 波数范围及点数，可直接给向量
        simulation.Mtime = 5;                 % 时间谐波截断阶数
        simulation.Nt = 256;                  % 单周期 Fourier 采样点数
    case 'tmm'
        simulation.kaOverPi = linspace(-1,1,181);
        simulation.temporalSlices = 1024;     % 正弦调制的单周期时间切片数
    case 'fdtd_field'
        simulation.stepsPerPeriod = 256;      % 每周期最少步数，必要时自动加密
        simulation.timeStepSafetyFactor = 0.5; % 相对模型最大稳定步长，范围 (0,1)
        simulation.simulationPeriods = 8;     % 总仿真周期数，正整数
        simulation.recordEvery = 2;           % 每隔多少步记录一次
        simulation.boundaryType = 'matched'; % open / matched / periodic / short
        simulation.precision = 'single';      % 历史数据精度：single / double
        simulation.modulationEnabled = true;
        simulation.modulationStartPeriods = 2; % 开始调制的 t/T
        simulation.modulationEndPeriods = Inf;
        simulation.source.type = 'thevenin';  % thevenin / current / none
        simulation.source.node = 1;           % 激励节点编号（从 1 开始）
        simulation.source.impedance = [];    % ohm，[] 跟随 physical.Zsource
        simulation.source.waveformFcn = [];  % 自定义 @(t) 波形；t 为秒，输出 V 或 A
        simulation.pulseAmplitude = 1;        % V（thevenin）或 A（current）
        simulation.pulseCenterPeriods = 0.8;  % 高斯脉冲中心 t/T
        simulation.pulseWidthPeriods = 0.18;  % 高斯振幅包络标准差 / T
        simulation.carrierFrequencyHz = [];  % Hz，[] 使用 fmHz/2
        simulation.initialState = struct('V0',[],'Q0',[], ...
            'IHalf0',[],'PhiHalf0',[],'I0Half0',[],'Qblock0',[]); % 可选初值，SI
    case 'fdtd_fft'
        simulation.kaOverPi = linspace(0,1,81); % 各高斯波包的中心波数 k_c*a/pi
        simulation.stepsPerPeriod = 128;
        simulation.timeStepSafetyFactor = 0.45;
        simulation.simulationPeriods = 16;    % 至少 2 个整数调制周期
        simulation.recordEvery = 1;           % 必须整除总步数
        simulation.boundaryType = 'open';     % open / matched / short
        simulation.precision = 'single';
        simulation.modulationEnabled = true;
        simulation.modulationStartPeriods = 0;
        simulation.modulationEndPeriods = Inf;
        simulation.pulseIntensityFwhmCells = 16; % |V|^2 的强度 FWHM，单位为单元数
        simulation.voltageAmplitude = 1;      % V，初始复电压波包幅值
        simulation.centerNode = [];          % [] 自动放在有限链中心
        simulation.probeOffsets = [-6 -3 0 3 6]; % 相对 centerNode 的探针偏移
        simulation.probeNodeIndices = [];    % 可直接给绝对节点编号，优先于偏移
        simulation.targetInitialFrequencyHz = []; % Hz，[] 使用 fmHz/2
        simulation.representativeKaOverPi = 0.65; % 保存完整场的代表波数
        simulation.initialTailTolerance = 1e-4;
        simulation.requireNoBoundaryArrival = true;
        simulation.zeroKPropagationDirection = 1; % k_c=0 时的方向：+1 / -1
        simulation.progressEvery = 10;        % 每隔多少个波数打印进度
        simulation.analysisPeriodRange = []; % [起始 结束] t/T，[] 使用整个仿真窗
        simulation.zeroPaddingFactor = 4;     % FFT 零填充倍率
        simulation.dynamicRangeDb = 60;       % 频谱显示动态范围，dB
        simulation.activeColumnRelativeThreshold = 1e-12;
        simulation.returnProbePower = false;  % 在 FFT 结果中附加各探针功率
        simulation.returnProbeSignals = false; % 在 FFT 结果中附加窗内探针信号
end
%% ==================== 参数设置区结束 ====================

physicalCfg = merge_settings(physical,physicalCfg,'physicalCfg');
simCfg = merge_settings(simulation,simCfg,'simCfg');
simCfg.showFigures = tl_internal('option','logical',simCfg,'showFigures',true);
if isempty(physicalCfg.cellCount)
    physicalCfg.cellCount = 64;
    if strcmp(mode,'fdtd_fft'), physicalCfg.cellCount = 192; end
end
model = tl_build_model(physicalCfg);
switch mode
    case 'pwe'
        result = run_pwe(model,simCfg);
    case 'tmm'
        result = run_tmm(model,simCfg);
    case 'fdtd_field'
        result = run_fdtd_field(model,simCfg);
    case 'fdtd_fft'
        result = run_fdtd_fft(model,simCfg);
end
result.mode = mode;
result.model = model;
result.physicalCfg = physicalCfg;
result.simCfg = simCfg;
end
% -------------------------------------------------------------------------
function result = run_pwe(model,cfg)
kScan = configured_k(model,cfg);
pweCfg = struct('Mtime',cfg.Mtime,'Nt',cfg.Nt);
fourier = tl_pwe_fourier(model,pweCfg);
pweBands = tl_pwe_bands(fourier,model,kScan,pweCfg);

if cfg.showFigures
    plot_bands(pweBands.kaOverPi,pweBands.omegaSelected, ...
        'Transmission-line Floquet PWE: selected physical branches');
end

fprintf(['PWE complete: topology=%s, M=%d, Nt=%d.  Positive Im(omega) ' ...
    'means growth under exp(i*k*x-i*omega*t).\n'], ...
    model.kind,pweCfg.Mtime,pweCfg.Nt);

result.pweBands = pweBands;
result.fourier = fourier;
result.pweCfg = pweCfg;
result.kScan = kScan;
end
% -------------------------------------------------------------------------
function result = run_tmm(model,cfg)
kScan = configured_k(model,cfg);
tmmCfg = struct('temporalSlices',cfg.temporalSlices);
tmmBands = tl_tmm_bands(model,kScan,tmmCfg);

if cfg.showFigures
    plot_bands(tmmBands.kaOverPi,tmmBands.omegaFolded, ...
        'Transmission-line temporal TMM: first Floquet zone');
end

fprintf('TMM complete: topology=%s, integration=%s, k points=%d.\n', ...
    model.kind,tmmBands.integrationName,numel(kScan));

result.tmmBands = tmmBands;
result.tmmCfg = tmmCfg;
result.kScan = kScan;
end
% -------------------------------------------------------------------------
function result = run_fdtd_field(model,cfg)
period = model.modulation.period;
fdtdCfg = configured_fdtd(model,cfg);
source = cfg.source;
if isempty(source.impedance), source.impedance = model.ports.Zsource; end
if isempty(source.waveformFcn)
    pulseAmplitude = tl_internal('option','real',cfg,'pulseAmplitude',1);
    pulseCenter = period*tl_internal('option','nonnegative',cfg,'pulseCenterPeriods',0.8);
    pulseWidth = period*tl_internal('option','positive',cfg,'pulseWidthPeriods',0.18);
    carrierHz = tl_internal('option','nonnegative',cfg,'carrierFrequencyHz', ...
        model.modulation.fmHz/2);
    source.waveformFcn = @(time) pulseAmplitude* ...
        exp(-0.5*((time-pulseCenter)/pulseWidth).^2).* ...
        cos(2*pi*carrierHz*(time-pulseCenter));
end
fdtdCfg.source = source;
initialNames = fieldnames(cfg.initialState);
for index = 1:numel(initialNames)
    name = initialNames{index};
    if ~isempty(cfg.initialState.(name))
        fdtdCfg.(name) = cfg.initialState.(name);
    end
end
field = tl_fdtd1d(model,fdtdCfg);

if cfg.showFigures
    figure('Color','w','Position',[100 100 1000 650]);
    tiledlayout(2,1,'TileSpacing','compact');
    nexttile;
    imagesc(field.node.x/model.cell.a,field.node.t/period,real(field.node.V));
    axis xy; colorbar;
    xlabel('node position x/a');
    ylabel('t/T');
    title('Node voltage V (real part)');
    nexttile;
    if strcmp(model.kind,'crow')
        magneticChannel = field.resonator;
        currentLabel = 'Centered resonator current I_0 (real part)';
    else
        magneticChannel = field.branch;
        currentLabel = 'Centered series current I (real part)';
    end
    imagesc(magneticChannel.x/model.cell.a,field.node.t/period, ...
        real(magneticChannel.IAtNodeTime));
    axis xy; colorbar;
    xlabel('branch position x/a');
    ylabel('t/T');
    title(currentLabel);
end

fprintf(['FDTD complete: dt*omegaMax=%.4g, records=%d, final relative ' ...
    'energy-ledger residual=%.3g.\n'],field.grid.stabilityNumber, ...
    numel(field.node.t),field.energy.relativeLedgerResidual(end));

result.field = field;
result.fdtdCfg = fdtdCfg;
end
% -------------------------------------------------------------------------
function result = run_fdtd_fft(model,cfg)
T = model.modulation.period;
kScan = configured_k(model,cfg);
scanCfg = configured_fdtd(model,cfg);
scanCfg.kScan = kScan;
scanCfg.pulseIntensityFwhmCells = cfg.pulseIntensityFwhmCells;
scanCfg.voltageAmplitude = cfg.voltageAmplitude;
scanCfg.centerNode = tl_internal('option','integer',cfg,'centerNode', ...
    round((model.finite.cellCount+1)/2),1);
if isempty(cfg.probeNodeIndices)
    scanCfg.probeNodeIndices = scanCfg.centerNode+cfg.probeOffsets;
else
    scanCfg.probeNodeIndices = cfg.probeNodeIndices;
end
scanCfg.targetInitialFrequencyHz = tl_internal('option','nonnegative', ...
    cfg,'targetInitialFrequencyHz',model.modulation.fmHz/2);
scanCfg.representativeK = tl_internal('option','real',cfg, ...
    'representativeKaOverPi',0.65)*pi/model.cell.a;
scanCfg.initialTailTolerance = cfg.initialTailTolerance;
scanCfg.requireNoBoundaryArrival = cfg.requireNoBoundaryArrival;
scanCfg.zeroKPropagationDirection = cfg.zeroKPropagationDirection;
scanCfg.progressEvery = cfg.progressEvery;

fftCfg = struct();
fftCfg.temporalPeriod = T;
analysisRange = cfg.analysisPeriodRange;
if isempty(analysisRange), analysisRange = [0 cfg.simulationPeriods]; end
if ~isnumeric(analysisRange) || ~isreal(analysisRange) || ...
        ~isvector(analysisRange) || numel(analysisRange) ~= 2 || ...
        any(~isfinite(analysisRange)) || analysisRange(1) < 0 || ...
        analysisRange(2) > cfg.simulationPeriods || ...
        diff(analysisRange) < 2-64*eps(max(abs(analysisRange)))
    error(['simCfg.analysisPeriodRange must lie within the simulation ' ...
        'and span at least two modulation periods.']);
end
fftCfg.analysisTimeRange = analysisRange(:).'*T;
fftCfg.zeroPaddingFactor = cfg.zeroPaddingFactor;
fftCfg.dynamicRangeDb = cfg.dynamicRangeDb;
fftCfg.activeColumnRelativeThreshold = cfg.activeColumnRelativeThreshold;
fftCfg.returnProbePower = cfg.returnProbePower;
fftCfg.returnProbeSignals = cfg.returnProbeSignals;
scanResult = tl_fdtd_gaussian_k_scan(model,scanCfg);
fftBands = tl_fdtd_fft_bands( ...
    scanResult.probeSignals,scanResult.time,kScan,fftCfg);
fftBands.kaOverPi = kScan*model.cell.a/pi;

%% Representative real-space field and reconstructed response

if cfg.showFigures
    representative = scanResult.representativeField;
    figure('Color','w','Position',[100 100 960 620]);
    imagesc(representative.node.x/model.cell.a, ...
        representative.node.t/T,real(representative.node.V));
    axis xy; colorbar;
    xlabel('node position x/a');
    ylabel('t/T');
    title(sprintf(['Representative finite-chain V(x,t), ' ...
        'k_c a/\\pi=%.3f'],representative.k*model.cell.a/pi));

    figure('Color','w','Position',[120 100 900 650]);
    imagesc(fftBands.kaOverPi,fftBands.omegaOverOmega,fftBands.spectrumDb);
    axis xy;
    ylim([-0.5 0.5]);
    colormap(parula(256));
    colorbar;
    caxis([-fftCfg.dynamicRangeDb 0]); %#ok<CAXIS> R2020a compatibility
    xlabel('Gaussian source centre k_c a/\pi');
    ylabel('Re(\omega)/\Omega');
    title('Finite-chain multi-probe V(t) FFT (per-k display normalization)');
end

fprintf(['FDTD-FFT complete: %d k centres, %d probes, intensity FWHM ' ...
    '%.3g cells, %d periods. Native Delta(omega/Omega)=%.4g; zero ' ...
    'padding changes only the plotted spacing.\n'],numel(kScan), ...
    fftBands.probeCount,scanCfg.pulseIntensityFwhmCells, ...
    fftBands.analysisPeriodCount, ...
    fftBands.nativeOmegaResolutionNormalized);
fprintf(['Boundary audit: tail amplitude %.3g, distance %.3g cells, ' ...
    'travel scale %.3g cells. Spectrum linewidth is not Im(omega).\n'], ...
    scanResult.initialEdgeAmplitudeBound, ...
    scanResult.distanceToBoundary/model.cell.a, ...
    scanResult.travelDistanceScale/model.cell.a);

result.fftBands = fftBands;
result.scanResult = scanResult;
result.scanCfg = scanCfg;
result.fftCfg = fftCfg;
result.kScan = kScan;
end
% -------------------------------------------------------------------------
function merged = merge_settings(defaults,input,label)
% Catch misspelled settings rather than silently using the default value.
if ~isstruct(input) || ~isscalar(input)
    error('%s must be a scalar struct.',label);
end
names = fieldnames(input);
if isempty(names)
    merged = defaults;
    return;
end
if isempty(fieldnames(defaults))
    merged = input; % optional provenance metadata
    return;
end
unknown = names(~isfield(defaults,names));
if ~isempty(unknown)
    error('Unknown %s field(s): %s.',label,strjoin(unknown,', '));
end
merged = defaults;
for index = 1:numel(names)
    name = names{index};
    if isstruct(defaults.(name))
        merged.(name) = merge_settings(defaults.(name),input.(name), ...
            [label '.' name]);
    else
        merged.(name) = input.(name);
    end
end
end

function kScan = configured_k(model,cfg)
if ~isnumeric(cfg.kaOverPi) || isempty(cfg.kaOverPi) || ...
        ~isreal(cfg.kaOverPi) || ~isvector(cfg.kaOverPi) || ...
        any(~isfinite(cfg.kaOverPi))
    error('simCfg.kaOverPi must be a nonempty finite real vector.');
end
kScan = cfg.kaOverPi(:).'*pi/model.cell.a;
end

function fdtdCfg = configured_fdtd(model,cfg)
T = model.modulation.period;
minimumSteps = tl_internal('option','integer',cfg,'stepsPerPeriod',[],1);
safety = tl_internal('option','fraction',cfg,'timeStepSafetyFactor',[]);
periodCount = tl_internal('option','integer',cfg,'simulationPeriods',[],1);
steps = max(minimumSteps,ceil(T/(safety*model.derived.maximumLeapfrogDt)));
fdtdCfg.dt = T/steps;
fdtdCfg.nSteps = periodCount*steps;
fdtdCfg.recordEvery = cfg.recordEvery;
fdtdCfg.boundaryType = cfg.boundaryType;
fdtdCfg.modulationEnabled = cfg.modulationEnabled;
fdtdCfg.modulationStart = T*tl_internal('option','nonnegative', ...
    cfg,'modulationStartPeriods',0);
fdtdCfg.modulationEnd = T*tl_internal('option','positive-or-inf', ...
    cfg,'modulationEndPeriods',Inf);
fdtdCfg.precision = cfg.precision;
end
% -------------------------------------------------------------------------
function plot_bands(kaOverPi,omega,titleText)
figure('Color','w','Position',[100 100 900 620]);
tiledlayout(2,1,'TileSpacing','compact');
nexttile;
plot(kaOverPi,real(omega)/(2*pi*1e6),'LineWidth',1.3);
xlabel('ka/\pi');
ylabel('Re(f) (MHz)');
title(titleText);
grid on; box on;
nexttile;
plot(kaOverPi,imag(omega)/(2*pi*1e6),'LineWidth',1.3);
xlabel('ka/\pi');
ylabel('Im(f) (MHz)');
grid on; box on;
end
