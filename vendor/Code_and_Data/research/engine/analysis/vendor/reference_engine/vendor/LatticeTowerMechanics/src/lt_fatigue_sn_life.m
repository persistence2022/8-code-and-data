function [life, audit] = lt_fatigue_sn_life(cycleRange, thickness, fatClass, p)



validateattributes(cycleRange, {'numeric'}, {'real', 'nonnegative'});
validateattributes(thickness, {'numeric'}, {'real', 'finite', 'positive'});
validateattributes(fatClass, {'numeric'}, {'real', 'finite', 'positive'});
if any(isnan(cycleRange), 'all')
    error('LatticeTowerOptimization:InvalidFatigueRange', 'Range contains NaN.');
end
p = lt_fatigue_options(p);
validateattributes(p.GammaM, {'numeric'}, {'scalar','real','finite','positive'});
validateattributes(p.GammaN, {'numeric'}, {'scalar','real','finite','positive'});
validateattributes(p.GammaF, {'numeric'}, {'scalar','real','finite','positive'});
gamma = p.GammaM * p.GammaN * p.GammaF;
if ~isscalar(gamma) || ~isfinite(gamma) || gamma <= 0 ...
        || ~isscalar(p.ReferenceThickness_mm) || p.ReferenceThickness_mm <= 0 ...
        || ~isfinite(p.ReferenceThickness_mm) || ~isscalar(p.ThicknessExponent) ...
        || ~isfinite(p.ThicknessExponent) || p.ThicknessExponent < 0
    error('LatticeTowerOptimization:InvalidSNParameters', 'Invalid S-N safety/thickness parameters.');
end
factor = max(1, (thickness / p.ReferenceThickness_mm).^p.ThicknessExponent);
designRange = cycleRange .* factor * gamma;
designRange = designRange + zeros(size(fatClass));
fatClass = fatClass + zeros(size(designRange));
switch char(p.SNModel)
    case 'continuous_two_slope'
        nr = p.SNReferenceCycles; nk = p.SNKneeCycles;
        mh = p.SNHighSlope; ml = p.SNLowSlope;
        if any(~isfinite([nr nk mh ml])) || any([nr mh ml] <= 0) || nk <= nr
            error('LatticeTowerOptimization:InvalidSNParameters', ...
                'Require finite positive slopes and Nknee>Nref>0.');
        end
        knee = fatClass * (nr / nk)^(1 / mh);
        life = inf(size(designRange)); high = designRange >= knee;
        low = designRange > 0 & ~high;
        life(high) = nr * (fatClass(high) ./ designRange(high)).^mh;
        life(low) = nk * (knee(low) ./ designRange(low)).^ml;
    case 'legacy_rounded'
        if any(fatClass ~= 45 & fatClass ~= 71, 'all')
            error('LatticeTowerOptimization:LegacyFATClass', 'Legacy supports FAT45 and FAT71 only.');
        end
        a1 = repmat(10^11.261, size(designRange));
        a2 = repmat(10^14.101, size(designRange)); knee = repmat(26.32, size(designRange));
        leg = fatClass == 71; a1(leg) = 10^11.855;
        a2(leg) = 10^15.091; knee(leg) = 41.52;
        high = designRange >= knee; low = designRange > 0 & ~high;
        life = inf(size(designRange));
        life(high) = a1(high) .* designRange(high).^(-3);
        life(low) = a2(low) .* designRange(low).^(-5);
    otherwise
        error('LatticeTowerOptimization:InvalidSNModel', 'Unknown S-N model: %s', p.SNModel);
end
audit.SNModel = p.SNModel; audit.DesignCycleRange_MPa = designRange;
audit.KneeCycleRange_MPa = knee; audit.ThicknessFactor = factor;
audit.StressConvention = 'cycle_range';
audit.FATDetailMappingStatus = 'inherited_detail_assignment_requires_project_verification';
end

