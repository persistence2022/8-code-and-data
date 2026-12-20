function p = lt_validate_fatigue_options(p)



p = lt_fatigue_options(p);
requireChoice(p, 'StressModel', {'legacy_unsigned_envelope','signed_fixed_fibre'});
requireChoice(p, 'MeanStressModel', {'none','goodman_tension','goodman_signed'});
requireChoice(p, 'PermanentMeanModel', {'none','lattice_self_weight'});
requireChoice(p, 'SNModel', {'legacy_rounded','continuous_two_slope'});
requireChoice(p, 'MarkovCachePolicy', {'hash','metadata'});
positive = {'AllowableDamage','ReferenceMoment_Nmm','UltimateStrength_MPa', ...
    'ReferenceThickness_mm','GammaM','GammaN','GammaF','FATLeg_MPa', ...
    'FATOther_MPa','SNReferenceCycles','SNKneeCycles','SNHighSlope','SNLowSlope', ...
    'TransferBatchSize'};
for k = 1:numel(positive), requireScalar(p, positive{k}, false); end
requireScalar(p, 'ThicknessExponent', true);
if p.TransferBatchSize ~= floor(p.TransferBatchSize)
    invalid('TransferBatchSize', 'must be a finite positive integer.');
end
if p.SNKneeCycles <= p.SNReferenceCycles
    invalid('SNKneeCycles', 'must exceed SNReferenceCycles.');
end
if ~isfinite(p.GammaM*p.GammaN*p.GammaF) || p.GammaM*p.GammaN*p.GammaF <= 0
    invalid('GammaM/GammaN/GammaF', 'product must remain finite and positive.');
end
if strcmp(p.SNModel, 'legacy_rounded') && ...
        any(~ismember([p.FATLeg_MPa p.FATOther_MPa], [45 71]))
    invalid('FATLeg_MPa/FATOther_MPa', 'legacy_rounded supports FAT45 and FAT71 only.');
end
if strcmp(p.StressModel, 'legacy_unsigned_envelope') ...
        && ~strcmp(p.PermanentMeanModel, 'none')
    invalid('PermanentMeanModel', 'legacy_unsigned_envelope requires none.');
end
requireVector(p, 'FibreAngles_deg'); requireVector(p, 'SpatialFractions');
t = p.SpatialFractions;
if any(t < 0 | t > 1) || ~any(t == 0) || ~any(t == 1)
    invalid('SpatialFractions', 'must lie in [0,1] and include both endpoints 0 and 1.');
end
for name = {'Enabled','CompressiveMeanCorrection'}
    if isfield(p, name{1})
        value = p.(name{1});
        if ~(islogical(value) || isnumeric(value)) || ~isscalar(value) ...
                || ~isreal(value) || ~isfinite(value) || ~ismember(value, [0 1])
            invalid(name{1}, 'must be scalar logical or numeric 0/1.');
        end
    end
end
for name = {'MarkovWorkbook','MySheet','MzSheet'}
    if isfield(p, name{1}) && ~isTextScalar(p.(name{1}))
        invalid(name{1}, 'must be a nonempty character row or string scalar.');
    end
end
end

function requireChoice(p, name, choices)
if ~isfield(p, name) || ~isTextScalar(p.(name)) ...
        || ~any(strcmp(p.(name), choices))
    invalid(name, ['must be one of: ' strjoin(choices, ', ') '.']);
end
end
function requireScalar(p, name, allowZero)
if ~isfield(p, name), invalid(name, 'is required.'); end
value = p.(name);
if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) ...
        || ~isfinite(value) || value < 0 || (~allowZero && value == 0)
    if allowZero, requirement = 'must be a finite nonnegative numeric scalar.';
    else, requirement = 'must be a finite positive numeric scalar.'; end
    invalid(name, requirement);
end
end
function requireVector(p, name)
value = p.(name);
if ~isnumeric(value) || ~isreal(value) || isempty(value) ...
        || ~isvector(value) || any(~isfinite(value))
    invalid(name, 'must be a nonempty finite real numeric vector.');
end
end
function valid = isTextScalar(value)
valid = (ischar(value) && isrow(value) && ~isempty(value)) ...
    || (isstring(value) && isscalar(value) && ~ismissing(value) && strlength(value) > 0);
end
function invalid(name, requirement)
error('LatticeTowerOptimization:InvalidFatigueOption', 'Fatigue.%s %s', name, requirement);
end
