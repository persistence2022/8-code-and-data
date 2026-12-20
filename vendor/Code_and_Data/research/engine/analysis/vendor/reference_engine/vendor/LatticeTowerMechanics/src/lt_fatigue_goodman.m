function [equivalentRange, audit] = lt_fatigue_goodman(cycleRange, meanStress, ultimate, mode)




validateattributes(cycleRange, {'numeric'}, {'real', 'nonnegative'});
validateattributes(meanStress, {'numeric'}, {'real', 'finite'});
validateattributes(ultimate, {'numeric'}, {'real', 'finite', 'positive', 'scalar'});
if any(isnan(cycleRange), 'all')
    error('LatticeTowerOptimization:InvalidFatigueRange', 'Range contains NaN.');
end
mode = validatestring(mode, {'none', 'goodman_tension', 'goodman_signed'});
equivalentRange = cycleRange + zeros(size(meanStress));
meanStress = meanStress + zeros(size(equivalentRange));
audit.MeanStressModel = mode;
audit.OutsideGoodmanDomain = false(size(equivalentRange));
if strcmp(mode, 'none'), return; end
correct = meanStress > 0;
if strcmp(mode, 'goodman_signed'), correct = meanStress ~= 0; end
valid = correct & meanStress < ultimate;
equivalentRange(valid) = equivalentRange(valid) .* ultimate ./ (ultimate - meanStress(valid));
audit.OutsideGoodmanDomain = meanStress >= ultimate;
equivalentRange(audit.OutsideGoodmanDomain & equivalentRange > 0) = inf;
end
