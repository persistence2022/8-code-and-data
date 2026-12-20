function [damage, audit, usable] = lt_fatigue_damage_range_only(transfer, thickness, fatClass, markov, p)






p = lt_fatigue_options(p);
if ~strcmp(p.MeanStressModel, 'none') || ~strcmp(p.SNModel, 'continuous_two_slope')
    error('LatticeTowerOptimization:RangeOnlyModel', ...
        'Range-only acceleration requires none + continuous_two_slope.');
end
transfer = transfer(:); thickness = thickness(:); fatClass = fatClass(:);
[~, sn] = lt_fatigue_sn_life(zeros(size(transfer)), thickness, fatClass, p);
lt_fatigue_goodman(0, 0, p.UltimateStrength_MPa, 'none');
n = numel(transfer); damage = zeros(n, 1); usable = true;
audit.Algorithm = 'exact_range_moment_prefix_suffix';
audit.InputBinCount = numel(markov.Cycles);
audit.PositiveCountBinCount = nnz(markov.Cycles > 0);
audit.AggregatedRangeCount = 0;
audit.PartitionSearchIterations = 0;
audit.NumericalFallbackRequired = false;
keep = markov.Cycles(:) > 0 & markov.CycleRange_Nmm(:) > 0;
if ~any(keep) || n == 0, return; end
[ranges, ~, group] = unique(markov.CycleRange_Nmm(keep));
counts = accumarray(group, markov.Cycles(keep), [], @sum);
ranges = ranges(:); counts = counts(:); b = numel(ranges);
audit.AggregatedRangeCount = b;
referenceRange = ranges(end); unitRange = ranges / referenceRange;
mh = p.SNHighSlope; ml = p.SNLowSlope;
weightedHigh = counts .* unitRange.^mh;
weightedLow = counts .* unitRange.^ml;


if any(~isfinite(counts)) || any(weightedHigh == 0 | weightedLow == 0) ...
        || any(~isfinite(weightedHigh) | ~isfinite(weightedLow))
    usable = false; audit.NumericalFallbackRequired = true; return;
end
lowPrefix = [0; cumsum(weightedLow)];
highSuffix = [flipud(cumsum(flipud(weightedHigh))); 0];
if any(~isfinite(lowPrefix)) || any(~isfinite(highSuffix))
    usable = false; audit.NumericalFallbackRequired = true; return;
end
scaleRange = abs(transfer) * referenceRange .* sn.ThicknessFactor ...
    * (p.GammaM * p.GammaN * p.GammaF);
knee = sn.KneeCycleRange_MPa;


lo = zeros(n, 1); hi = repmat(b, n, 1);
while any(lo < hi)
    rows = find(lo < hi); middle = floor((lo(rows) + hi(rows) + 1) / 2);
    below = unitRange(middle) .* scaleRange(rows) < knee(rows);
    lo(rows(below)) = middle(below); hi(rows(~below)) = middle(~below) - 1;
    audit.PartitionSearchIterations = audit.PartitionSearchIterations + 1;
end
lowMoment = lowPrefix(lo + 1); highMoment = highSuffix(lo + 1);


finitePositive = scaleRange > 0 & isfinite(scaleRange);
damage(isinf(scaleRange)) = Inf;
rows = find(finitePositive);
[lowDamage, lowUnstable] = momentDamage(lowMoment(rows), scaleRange(rows), ...
    knee(rows), ml, p.SNKneeCycles);
[highDamage, highUnstable] = momentDamage(highMoment(rows), scaleRange(rows), ...
    fatClass(rows), mh, p.SNReferenceCycles);
if lowUnstable || highUnstable
    usable = false; audit.NumericalFallbackRequired = true; return;
end
damage(rows) = lowDamage + highDamage;
end

function [contribution, unstable] = momentDamage(moment, scale, reference, slope, cycles)
contribution = zeros(size(moment)); keep = moment > 0; unstable = false;
if ~any(keep), return; end
ratio = scale(keep) ./ reference(keep);
coefficient = ratio.^slope / cycles;
value = coefficient .* moment(keep);


if any(~isfinite(coefficient) | coefficient == 0 | isnan(value))
    unstable = true; return;
end
contribution(keep) = value;
end
