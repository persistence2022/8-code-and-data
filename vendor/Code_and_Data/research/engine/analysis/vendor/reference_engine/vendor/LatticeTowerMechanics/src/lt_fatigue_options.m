function p = lt_fatigue_options(p)


defaults = struct('StressModel', 'legacy_unsigned_envelope', ...
    'FibreAngles_deg', 0:15:345, 'SpatialFractions', [0 .25 .5 .75 1], ...
    'PermanentMeanModel', 'none', 'SNModel', 'legacy_rounded', ...
    'FATLeg_MPa', 71, 'FATOther_MPa', 45, 'ThicknessExponent', .25, ...
    'SNReferenceCycles', 2e6, 'SNKneeCycles', 1e7, ...
    'SNHighSlope', 3, 'SNLowSlope', 5, 'MarkovCachePolicy', 'hash');
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(p, names{k}), p.(names{k}) = defaults.(names{k}); end
end
if ~isfield(p, 'MeanStressModel')
    p.MeanStressModel = 'goodman_tension';
    if isfield(p, 'CompressiveMeanCorrection') && p.CompressiveMeanCorrection
        p.MeanStressModel = 'goodman_signed';
    end
end
end
