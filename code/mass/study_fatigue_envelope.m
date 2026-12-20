function fatigue = study_fatigue_envelope(model, system, sections, sectionID, cfg, anglesRad)






p = lt_fatigue_options(cfg.Fatigue);
nElement = height(model.Elements); nAngle = numel(anglesRad);
nDof = 6 * size(model.Nodes, 1); reference = p.ReferenceMoment_Nmm;
legacy = strcmp(p.StressModel, 'legacy_unsigned_envelope');
if ~legacy && ~strcmp(p.StressModel, 'signed_fixed_fibre')
    error('LatticeTowerOptimization:InvalidFatigueStressModel', 'Unknown fatigue stress model.');
end
includeGravity = strcmp(p.PermanentMeanModel, 'lattice_self_weight');
if ~includeGravity && ~strcmp(p.PermanentMeanModel, 'none')
    error('LatticeTowerOptimization:InvalidPermanentMeanModel', 'Unknown permanent mean model.');
end
if legacy && includeGravity
    error('LatticeTowerOptimization:LegacyPermanentMean', 'Legacy mode requires PermanentMeanModel=none.');
end
if legacy
    phi = NaN; stations = 0; nSite = 1;
else
    phi = deg2rad(p.FibreAngles_deg(:));


    stations = p.SpatialFractions(:);
    nSite = numel(phi) * numel(stations);
end
loads = zeros(nDof, nAngle + 1 + includeGravity);
for a = 1:nAngle
    loads(:, a) = lt_external_load_vector(model, [reference 0 0 0 1], anglesRad(a));
end
loads(:, nAngle + 1) = lt_external_load_vector(model, [0 reference 0 0 1], 0);
if includeGravity, loads(:, end) = system.FGravity; end
u = lt_solve_loads(system, loads, cfg);
transferMy = zeros(nElement, nSite, nAngle); transferMz = zeros(nElement, nSite);
permanentMean = zeros(nElement, nSite);
gammaG = zeros(1, size(loads, 2));
if includeGravity, gammaG(end) = 1; end
for e = 1:nElement
    cache = system.ElementCache{e}; section = sections(cache.SectionID, :);
    forces = beam_recover_linear(cache, u(cache.Dofs, :), gammaG);
    if legacy
        axial = max(abs(forces([1 7], :)), [], 1);
        bending = max(hypot(forces([5 11], :), forces([6 12], :)), [], 1);
        stress = axial / section.Area_mm2 + bending / section.W_mm3;
    else
        stress = zeros(nSite, size(loads, 2));
        q = zeros(3, size(loads, 2));
        if includeGravity, q(:, end) = cache.QGravityLocal_N_per_mm; end
        for s = 1:numel(stations)
            rows = (s - 1) * numel(phi) + (1:numel(phi));
            cutForce = lt_section_force_at(forces, q, cache.Length, stations(s));
            stress(rows, :) = lt_stress_fixed_fibre(cutForce, section, phi);
        end
    end
    transferMy(e, :, :) = reshape(stress(:, 1:nAngle) / reference, 1, nSite, nAngle);
    transferMz(e, :) = stress(:, nAngle + 1).' / reference;
    if includeGravity, permanentMean(e, :) = stress(:, end).'; end
end
mySource = lt_read_markov(p.MarkovWorkbook, p.MySheet, p.MarkovCachePolicy);
mzSource = lt_read_markov(p.MarkovWorkbook, p.MzSheet, p.MarkovCachePolicy);
my = compactMarkov(mySource); mz = compactMarkov(mzSource);
elementSectionID = sectionID(model.Elements.GroupID);
thickness = sections.T_mm(elementSectionID);
fatClass = repmat(p.FATOther_MPa, nElement, 1);
fatClass(model.Elements.MemberClass == 1) = p.FATLeg_MPa;
[dMy, auditMy] = study_fatigue_damage_transfers(transferMy(:), ...
    repmat(permanentMean(:), nAngle, 1), repmat(thickness, nSite * nAngle, 1), ...
    repmat(fatClass, nSite * nAngle, 1), my, p);
[dMz, auditMz] = study_fatigue_damage_transfers(transferMz(:), permanentMean(:), ...
    repmat(thickness, nSite, 1), repmat(fatClass, nSite, 1), mz, p);
dMy = reshape(dMy, nElement, nSite, nAngle); dMz = reshape(dMz, nElement, nSite);
combined = dMy + repmat(dMz, 1, 1, nAngle);
[totalDamage, siteAngleIndex] = max(reshape(combined, nElement, []), [], 2);
[siteIndex, angleIndex] = ind2sub([nSite nAngle], siteAngleIndex);
selectedMy = sub2ind([nElement nSite nAngle], (1:nElement).', siteIndex, angleIndex);
selectedMz = sub2ind([nElement nSite], (1:nElement).', siteIndex);
damageMy = reshape(max(dMy, [], 2), nElement, nAngle);
[worstMy, myAngleIndex] = max(damageMy, [], 2);
[maximumDamage, criticalElement] = max(totalDamage);
angleDegrees = rad2deg(anglesRad(:));
fatigue.MemberDamageMy = damageMy;
fatigue.MemberWorstDamageMy = worstMy;
fatigue.MemberDamageMz = max(dMz, [], 2);
fatigue.MemberMyDamageAtCriticalSite = dMy(selectedMy);
fatigue.MemberMzDamageAtCriticalSite = dMz(selectedMz);
fatigue.MemberTotalDamage = totalDamage;
fatigue.MemberCriticalMyAngle_deg = angleDegrees(myAngleIndex);
fatigue.MemberCriticalCombinationAngle_deg = angleDegrees(angleIndex);
fatigue.MemberCriticalSiteIndex = siteIndex;
fatigue.MaximumDamage = maximumDamage; fatigue.CriticalElement = criticalElement;
fatigue.CriticalOriginalElement = model.Elements.OriginalElementID(criticalElement);
fatigue.CriticalAngleDeg = angleDegrees(angleIndex(criticalElement));
fatigue.GroupDamage = accumarray(model.Elements.GroupID, totalDamage, [height(model.Groups) 1], @max, 0);
fatigue.TransferMy_MPa_per_Nmm = transferMy;
fatigue.TransferMz_MPa_per_Nmm = transferMz;
if legacy
    fatigue.TransferMy_MPa_per_Nmm = reshape(transferMy, nElement, nAngle);
end
fatigue.PermanentMeanStress_MPa = permanentMean;
fatigue.Options = p;
fatigue.StressModel = p.StressModel; fatigue.MeanStressModel = p.MeanStressModel;
fatigue.SNModel = p.SNModel;
fatigue.ResidualStressStateVerified = false;
fatigue.UltimateStrengthStatus = 'configured_parameter_not_verified_as_material_ultimate_strength';
if strcmp(p.MeanStressModel, 'none')
    fatigue.MeanStressModelStatus = 'welded_range_reference_without_mean_stress_bonus';
else
    fatigue.MeanStressModelStatus = 'sensitivity_only_residual_stress_and_ultimate_strength_not_validated';
end
fatigue.ChannelCombination = 'sum_of_marginal_channel_damage_at_same_site';
fatigue.JointChannelHistoryAvailable = false;
fatigue.PhysicalCertificationStatus = 'not_joint_multiaxial_or_local_weld_fatigue_certification';
fatigue.FATDetailMappingStatus = 'inherited_FAT71_leg_FAT45_other_requires_detail_verification';
fatigue.PermanentMeanStatus = p.PermanentMeanModel;
fatigue.PermanentMeanScope = 'lattice_self_weight_only_when_selected_no_inferred_top_load_or_residual_stress';
fatigue.GoodmanDomainExceeded = any(auditMy.OutsideGoodmanDomain) || any(auditMz.OutsideGoodmanDomain);
fatigue.MarkovSHA256 = {mySource.SourceSHA256, mzSource.SourceSHA256};
fatigue.CycleAxisMeaning = 'cycle_range';
fatigue.SiteSamplingIsConverged = false;
if legacy
    fatigue.SiteFibreAngle_deg = NaN; fatigue.SiteFraction = NaN;
else
    fatigue.SiteFibreAngle_deg = repmat(p.FibreAngles_deg(:), numel(stations), 1);
    fatigue.SiteFraction = repelem(stations, numel(phi));
end
fatigue.MemberCriticalFibreAngle_deg = fatigue.SiteFibreAngle_deg(siteIndex);
fatigue.MemberCriticalStationFraction = fatigue.SiteFraction(siteIndex);
fatigue.MemberCriticalFraction = fatigue.MemberCriticalStationFraction;
end

function compact = compactMarkov(markov)
[row, column] = find(markov.Cycles > 0);
index = sub2ind(size(markov.Cycles), row, column);
compact.Mean_Nmm = markov.Mean_kNm(row) * 1e6;
compact.CycleRange_Nmm = markov.CycleRange_kNm(column) * 1e6;
compact.Cycles = markov.Cycles(index);
end



