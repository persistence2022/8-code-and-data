function [damage, audit] = study_fatigue_damage_transfers(transfer, permanentMean, ...
    thickness, fatClass, markov, p)


p = lt_fatigue_options(p);
validateattributes(p.TransferBatchSize, {'numeric'}, {'scalar','real','finite','positive','integer'});
transfer = transfer(:); thickness = thickness(:); fatClass = fatClass(:);
if isscalar(permanentMean), permanentMean = repmat(permanentMean, size(transfer)); end
permanentMean = permanentMean(:); n = numel(transfer);
if any([numel(thickness) numel(fatClass) numel(permanentMean)] ~= n)
    error('LatticeTowerOptimization:FatigueBatchShape', 'Transfer/material arrays must align.');
end
validateattributes(transfer, {'numeric'}, {'real', 'finite'});
validateattributes(permanentMean, {'numeric'}, {'real', 'finite'});
validateattributes(markov.Cycles, {'numeric'}, {'real', 'finite', 'nonnegative'});
validateattributes(markov.CycleRange_Nmm, {'numeric'}, {'real', 'finite', 'nonnegative'});
validateattributes(markov.Mean_Nmm, {'numeric'}, {'real', 'finite'});
count = numel(markov.Cycles);
if numel(markov.Mean_Nmm) ~= count || numel(markov.CycleRange_Nmm) ~= count
    error('LatticeTowerOptimization:FatigueMarkovShape', 'Compact Markov arrays must align.');
end
keep = markov.Cycles(:) > 0;
meanMoment = markov.Mean_Nmm(keep).'; rangeMoment = markov.CycleRange_Nmm(keep).';
cycles = markov.Cycles(keep).'; damage = zeros(n, 1);
audit.OutsideGoodmanDomain = false(n, 1);
audit.Algorithm = 'direct_bin_block';
if ~any(keep)
    audit.CombinationStatus = 'single_marginal_channel';
    return;
end
if strcmp(p.MeanStressModel, 'none') && strcmp(p.SNModel, 'continuous_two_slope')
    [fastDamage, fastAudit, usable] = study_fatigue_damage_range_only( ...
        transfer, thickness, fatClass, markov, p);
    audit.RangeMoment = fastAudit;
    if usable
        damage = fastDamage; audit.Algorithm = fastAudit.Algorithm;
        audit.CombinationStatus = 'single_marginal_channel';
        return;
    end
end
for first = 1:p.TransferBatchSize:n
    rows = first:min(first + p.TransferBatchSize - 1, n);
    meanStress = transfer(rows) * meanMoment + permanentMean(rows);
    range = abs(transfer(rows)) * rangeMoment;
    [equivalent, domain] = lt_fatigue_goodman(range, meanStress, p.UltimateStrength_MPa, p.MeanStressModel);
    life = lt_fatigue_sn_life(equivalent, thickness(rows), fatClass(rows), p);
    damage(rows) = sum(cycles ./ life, 2);
    audit.OutsideGoodmanDomain(rows) = any(domain.OutsideGoodmanDomain, 2);
end
audit.CombinationStatus = 'single_marginal_channel';
end



