function varargout = tl_internal(action,varargin)
%TL_INTERNAL Shared private helpers for the transmission-line module.
% Dispatch to local functions so all six helpers stay in one private file.
switch action
    case 'option'
        [varargout{1:nargout}] = option(varargin{:});
    case 'time_layers'
        [varargout{1:nargout}] = time_layers(varargin{:});
    case 'normalize_eigenvectors'
        [varargout{1:nargout}] = normalize_eigenvectors(varargin{:});
    case 'match_modes'
        [varargout{1:nargout}] = match_modes(varargin{:});
    case 'static_omega'
        [varargout{1:nargout}] = static_omega(varargin{:});
    case 'fold_power'
        [varargout{1:nargout}] = fold_power(varargin{:});
    otherwise
        error('Unknown transmission-line helper: %s.',action);
end
end

% -------------------------------------------------------------------------
function value = option(rule,cfg,name,defaultValue,constraint)
%OPTION Shared validation of scalar solver options; [] uses the default.
if isfield(cfg,name) && ~isempty(cfg.(name))
    value = cfg.(name);
else
    value = defaultValue;
end
switch rule
    case 'text'
        if isstring(value) && isscalar(value), value = char(value); end
        if ~ischar(value) || size(value,1) ~= 1
            error('%s must be a text scalar.',name);
        end
        match = strcmpi(value,constraint);
        if ~any(match)
            error('%s must be one of: %s.',name,strjoin(constraint,', '));
        end
        value = constraint{find(match,1)};
        return;
    case 'logical'
        if ~islogical(value) || ~isscalar(value)
            error('%s must be a logical scalar.',name);
        end
        return;
end
if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ...
        isnan(value) || (isinf(value) && ~strcmp(rule,'positive-or-inf'))
    error('%s must be a real numeric scalar (finite unless Inf is allowed).',name);
end
switch rule
    case 'real'
        valid = true;
    case {'positive','positive-or-inf'}
        valid = value > 0;
    case 'nonnegative'
        valid = value >= 0;
    case 'integer'
        valid = value == round(value) && value >= constraint;
    case 'fraction'
        valid = value > 0 && value < 1;
    case 'fraction-or-zero'
        valid = value >= 0 && value < 1;
    otherwise
        error('Unknown option validation rule: %s.',rule);
end
if ~valid
    if strcmp(rule,'integer')
        error('%s must be an integer not smaller than %d.',name,constraint);
    end
    error('%s does not satisfy the %s constraint.',name,rule);
end
end

% -------------------------------------------------------------------------
function [midpoints,durations,integrationName] = time_layers(model,count)
%TIME_LAYERS One period, including every square-wave time interface.
T = model.modulation.period;
if strcmp(model.modulation.type,'square')
    phase = mod(model.modulation.phase,2*pi);
    boundaries = [0,2*pi*model.modulation.dutyCycle];
    times = mod(boundaries-phase,2*pi)/model.modulation.OmegaRadPerSec;
    times = times(times > 64*eps(T) & times < T-64*eps(T));
    times = unique(sort([0,times,T]));
    durations = diff(times);
    midpoints = times(1:end-1)+durations/2;
    integrationName = 'exact-square-layers';
else
    durations = repmat(T/count,1,count);
    midpoints = ((1:count)-0.5)*T/count;
    integrationName = 'midpoint-expm';
end
end

% -------------------------------------------------------------------------
function [V,W,conditionNumber] = normalize_eigenvectors(V,W)
%NORMALIZE_EIGENVECTORS Unit left/right vectors and eigenvalue sensitivity.
nv = vecnorm(V);
nw = vecnorm(W);
if any(~isfinite([nv nw])) || any([nv nw] == 0)
    error('The eigensolver returned an invalid left or right eigenvector.');
end
V = V./nv;
W = W./nw;
conditionNumber = (1./max(abs(sum(conj(W).*V,1)),realmin)).';
end

% -------------------------------------------------------------------------
function order = match_modes(overlap)
%MATCH_MODES Exact assignment for the two-to-four-state TL bulk models.
n = size(overlap,1);
candidate = perms(1:n);
indices = (1:n)+n*(candidate-1);
[~,best] = max(sum(overlap(indices),2));
order = candidate(best,:);
end

% -------------------------------------------------------------------------
function [upper,lower] = static_omega(ka,Ls,S,C,L0,Cblock)
%STATIC_OMEGA Lossless LC dispersion, including finite DC-block capacitance.
% Inputs may be compatible arrays for component-tolerance sampling.
acousticSquared = 4*sin(ka/2).^2./((Ls+2*S.*cos(ka)).*C);
sumSquared = acousticSquared+1./(L0.*C)+1./(L0.*Cblock);
productSquared = acousticSquared./(L0.*Cblock);
upperSquared = (sumSquared+sqrt(max( ...
    sumSquared.^2-4*productSquared,0)))/2;
upper = sqrt(upperSquared);
lower = sqrt(productSquared./max(upperSquared,realmin));
end

% -------------------------------------------------------------------------
function [folded,orders] = fold_power(raw,rawOrders,nFold)
%FOLD_POWER Sum physical DFT bins modulo Omega along the first dimension.
% Integer-bin mapping works for centered/unshifted and odd/even input grids.
% Every remaining dimension (probe, channel or k) is retained independently.
shape = size(raw);
mapping = sparse(mod(rawOrders(:),nFold)+1,(1:shape(1)).', ...
    1,nFold,shape(1));
orders = (-floor(nFold/2):ceil(nFold/2)-1).';
folded = mapping(mod(orders,nFold)+1,:)*reshape(raw,shape(1),[]);
folded = reshape(folded,[nFold,shape(2:end)]);
end
