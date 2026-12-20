function envelope = study_connection_envelope(E, evaluationMode)


if nargin<2, evaluationMode='full'; end
model=E.Model;sections=E.Sections;sectionID=E.OriginalIDs;cfg=E.Cfg;assert(E.Options.Segments==1 && E.Options.SwayRatio==0 && E.Options.BowRatio==0,'study:PhysicalMemberEnvelopeOnly');
fatigueEvaluator=@study_fatigue_envelope;
system=beam_assemble(E,sectionID);system.ConditionEstimate=condest(system.KScaled);assert(system.ConditionEstimate<=cfg.Analysis.MaximumConditionEstimate);
anglesRad=lt_load_angles(cfg);
nAngle=numel(anglesRad); nLoadCase=size(cfg.Load.Matrix,1);
nCombination=nAngle*nLoadCase; nFullDof=6*size(model.Nodes,1);
nElement=height(model.Elements); nGroup=height(model.Groups);
loadCaseIndex=repelem((1:nLoadCase).',nAngle);
angleIndex=repmat((1:nAngle).',nLoadCase,1);
batchSize=cfg.Analysis.LoadBatchSize;
memberStrength=zeros(nElement,1); memberStability=zeros(nElement,1);
memberSlenderness=zeros(nElement,1); memberDoverT=zeros(nElement,1);
memberDoverTLibrary=zeros(nElement,1); memberDoverTCodeLimit=zeros(nElement,1);
memberLambda=zeros(nElement,1); memberPhi=ones(nElement,1);
strengthCase=nan(nElement,1); strengthAngle=nan(nElement,1);
stabilityCase=nan(nElement,1); stabilityAngle=nan(nElement,1);
strengthData=nan(nElement,10); stabilityData=nan(nElement,10);
topUx=zeros(nCombination,1); topUy=topUx; topUz=topUx;
baseForce=zeros(nCombination,3); baseMoment=baseForce;
forceResidualNorm=zeros(nCombination,1); momentResidualNorm=forceResidualNorm;
forceScale=forceResidualNorm; momentScale=forceResidualNorm;
maximumReducedSolveResidual=0; iterativeRefinements=0;
if cfg.Analysis.StoreAllDisplacements
    fullDisplacements=zeros(nFullDof,nCombination);
end
masterTranslations=6*(model.MasterNode-1)+(1:3);
baseDofs=reshape((6*(model.BaseNodes(:)-1)+(1:6)).',[],1);
for batchStart=1:batchSize:nCombination
    ids=batchStart:min(batchStart+batchSize-1,nCombination);
    fullLoads=zeros(nFullDof,numel(ids));
    for j=1:numel(ids)
        k=ids(j); row=cfg.Load.Matrix(loadCaseIndex(k),:);
        fullLoads(:,j)=lt_external_load_vector(model,row,anglesRad(angleIndex(k))) ...
            +row(5)*system.FGravity;
    end
    [u,solveAudit]=lt_solve_loads(system,fullLoads,cfg);
    maximumReducedSolveResidual=max(maximumReducedSolveResidual, ...
        solveAudit.MaximumRelativeResidual);
    iterativeRefinements=max(iterativeRefinements,solveAudit.IterativeRefinements);
    if cfg.Analysis.StoreAllDisplacements, fullDisplacements(:,ids)=u; end
    topUx(ids)=u(masterTranslations(1),:).';
    topUy(ids)=u(masterTranslations(2),:).';
    topUz(ids)=u(masterTranslations(3),:).';
    residual=system.K*u-fullLoads;
    reactions=zeros(size(residual)); reactions(baseDofs,:)=residual(baseDofs,:);
    [bf,bm]=lt_nodal_resultants(reactions,model.Nodes);
    [ef,em,fs,ms]=lt_nodal_resultants(fullLoads,model.Nodes);
    baseForce(ids,:)=bf; baseMoment(ids,:)=bm;
    forceResidualNorm(ids)=vecnorm(bf+ef,2,2);
    momentResidualNorm(ids)=vecnorm(bm+em,2,2);
    forceScale(ids)=fs; momentScale(ids)=ms;
    gammaG=cfg.Load.Matrix(loadCaseIndex(ids),5).';
    for elementID=1:nElement
        cache=system.ElementCache{elementID};
        pLocal=beam_recover_linear(cache,u(cache.Dofs,:),gammaG);
        qLocal=cache.QGravityLocal_N_per_mm*gammaG;
        check=lt_check_element_batch(pLocal,sections(cache.SectionID,:), ...
            cache.Length,model.Elements.MemberClass(elementID),cfg,qLocal);
        memberSlenderness(elementID)=check.Slenderness;
        memberDoverT(elementID)=check.DoverTRatio;
        memberDoverTLibrary(elementID)=check.DoverTLibraryBoundRatio;
        memberDoverTCodeLimit(elementID)=check.DoverTCodeLimit;
        memberLambda(elementID)=check.Lambda; memberPhi(elementID)=check.Phi;
        [value,j]=max(check.Strength);
        if value>memberStrength(elementID)
            memberStrength(elementID)=value; k=ids(j);
            strengthCase(elementID)=loadCaseIndex(k);
            strengthAngle(elementID)=angleIndex(k);
            strengthData(elementID,:)=responseAt(check,j);
        end
        [value,j]=max(check.Stability);
        if value>memberStability(elementID)
            memberStability(elementID)=value; k=ids(j);
            stabilityCase(elementID)=loadCaseIndex(k);
            stabilityAngle(elementID)=angleIndex(k);
            stabilityData(elementID,:)=responseAt(check,j);
        end
    end
end
relativeForceResidual=forceResidualNorm./forceScale;
relativeMomentResidual=momentResidualNorm./momentScale;
relativeEquilibriumResidual=max(relativeForceResidual,relativeMomentResidual);
[maximumEquilibriumResidual,criticalEquilibriumCombination]=max(relativeEquilibriumResidual);
if maximumEquilibriumResidual>cfg.Analysis.EquilibriumTolerance
    error('LatticeTowerOptimization:EquilibriumFailure', ...
        'Combination %d has scaled force/moment equilibrium residual %.3e above %.3e.', ...
        criticalEquilibriumCombination,maximumEquilibriumResidual,cfg.Analysis.EquilibriumTolerance);
end
if cfg.Frequency.Enabled
    modal=lt_modal_analysis(model,system,sections,sectionID,cfg);
else
    modal.Frequencies_Hz=NaN; modal.FirstFrequency_Hz=NaN;
    modal.RawSeparationRatio=inf; modal.RobustSeparationRatio=inf;
    modal.ConstraintRatio=0; modal.TubularMass_kg=0;
    modal.TransitionPieceMass_kg=0; modal.TopEquipmentMass_kg=0;
    modal.TotalExternalDynamicMass_kg=0; modal.TopEquivalentMass_kg=0;
    modal.TubularSegmentCount=0; modal.HubElevation_mm=NaN;
end

memberMaximum = zeros(nElement, 1);
memberCriticalCase = nan(nElement, 1);
memberCriticalAngleDeg = nan(nElement, 1);
memberCriticalMode = strings(nElement, 1);
memberCriticalData = nan(nElement, 10);
memberLoadMaximum = zeros(nElement, 1);
memberLoadCase = nan(nElement, 1);
memberLoadAngleDeg = nan(nElement, 1);
memberLoadMode = strings(nElement, 1);
memberLoadData = nan(nElement, 10);
memberConstraintRatio = zeros(nElement, 1);
memberGoverningConstraint = strings(nElement, 1);

for elementID = 1:nElement
    structuralValues = [memberStrength(elementID), ...
        memberStability(elementID), memberSlenderness(elementID)];
    [memberMaximum(elementID), structuralIndex] = max(structuralValues);
    switch structuralIndex
        case 1
            memberCriticalMode(elementID) = "strength";
            memberCriticalCase(elementID) = strengthCase(elementID);
            memberCriticalAngleDeg(elementID) = ...
                angleFromIndex(strengthAngle(elementID), anglesRad);
            memberCriticalData(elementID, :) = strengthData(elementID, :);
        case 2
            memberCriticalMode(elementID) = "stability";
            memberCriticalCase(elementID) = stabilityCase(elementID);
            memberCriticalAngleDeg(elementID) = ...
                angleFromIndex(stabilityAngle(elementID), anglesRad);
            memberCriticalData(elementID, :) = stabilityData(elementID, :);
        case 3
            memberCriticalMode(elementID) = "slenderness";
            memberCriticalData(elementID, 5:6) = ...
                [memberLambda(elementID), memberPhi(elementID)];
    end

    [memberLoadMaximum(elementID), loadIndex] = max( ...
        structuralValues(1:2));
    if loadIndex == 1
        memberLoadMode(elementID) = "strength";
        memberLoadCase(elementID) = strengthCase(elementID);
        memberLoadAngleDeg(elementID) = ...
            angleFromIndex(strengthAngle(elementID), anglesRad);
        memberLoadData(elementID, :) = strengthData(elementID, :);
    else
        memberLoadMode(elementID) = "stability";
        memberLoadCase(elementID) = stabilityCase(elementID);
        memberLoadAngleDeg(elementID) = ...
            angleFromIndex(stabilityAngle(elementID), anglesRad);
        memberLoadData(elementID, :) = stabilityData(elementID, :);
    end

end

topHorizontal = hypot(topUx, topUy);
if isfinite(cfg.Design.TopDisplacementLimit)
    displacementConstraintRatio = max(topHorizontal) ...
        / cfg.Design.TopDisplacementLimit;
else
    displacementConstraintRatio = 0;
end
angleDegByCombination = rad2deg(anglesRad(angleIndex));
angleDegByCombination = angleDegByCombination(:);
topDisplacement = table((1:nCombination).', loadCaseIndex, ...
    angleDegByCombination, topUx, topUy, topUz, topHorizontal, ...
    'VariableNames', {'Combination', 'LoadCase', 'Angle_deg', ...
    'Ux_mm', 'Uy_mm', 'Uz_mm', 'Horizontal_mm'});






preliminaryRatio = max([max(memberMaximum) ...
    / cfg.Design.UtilizationTarget, max(memberDoverT), ...
    displacementConstraintRatio, modal.ConstraintRatio]);
shortCircuitFatigue = cfg.Fatigue.Enabled ...
    && cfg.Analysis.ShortCircuitFatigue ...
    && strcmpi(char(evaluationMode), 'screened') ...
    && preliminaryRatio > 1 + cfg.Optimization.GrowTolerance;
if cfg.Fatigue.Enabled && ~shortCircuitFatigue
    fatigue = fatigueEvaluator(model, system, sections, sectionID, ...
        cfg, anglesRad);
    fatigue.Evaluated = true;
else
    fatigue.MaximumDamage = 0;
    fatigue.MemberTotalDamage = zeros(nElement, 1);
    fatigue.MemberWorstDamageMy = zeros(nElement, 1);
    fatigue.MemberDamageMz = zeros(nElement, 1);
    fatigue.MemberCriticalMyAngle_deg = nan(nElement, 1);
    fatigue.GroupDamage = zeros(nGroup, 1);
    fatigue.CriticalElement = NaN;
    fatigue.CriticalOriginalElement = NaN;
    fatigue.CriticalAngleDeg = NaN;
    fatigue.Evaluated = false;
end

for elementID = 1:nElement
    structuralConstraintRatio = memberMaximum(elementID) ...
        / cfg.Design.UtilizationTarget;
    if memberDoverT(elementID) > structuralConstraintRatio
        memberConstraintRatio(elementID) = memberDoverT(elementID);
        memberGoverningConstraint(elementID) = "D-over-t-code";
    else
        memberConstraintRatio(elementID) = structuralConstraintRatio;
        memberGoverningConstraint(elementID) = ...
            memberCriticalMode(elementID);
    end
    fatigueRatio = fatigue.MemberTotalDamage(elementID) ...
        / cfg.Fatigue.AllowableDamage;
    if fatigueRatio > memberConstraintRatio(elementID)
        memberConstraintRatio(elementID) = fatigueRatio;
        memberGoverningConstraint(elementID) = "fatigue";
    end
end

groupMaximum = accumarray(model.Elements.GroupID, memberMaximum, ...
    [nGroup, 1], @max, 0);
groupStrength = accumarray(model.Elements.GroupID, memberStrength, ...
    [nGroup, 1], @max, 0);
groupStability = accumarray(model.Elements.GroupID, memberStability, ...
    [nGroup, 1], @max, 0);
groupSlenderness = accumarray(model.Elements.GroupID, memberSlenderness, ...
    [nGroup, 1], @max, 0);
groupDoverT = accumarray(model.Elements.GroupID, memberDoverT, ...
    [nGroup, 1], @max, 0);
groupDoverTLibrary = accumarray(model.Elements.GroupID, ...
    memberDoverTLibrary, [nGroup, 1], @max, 0);
groupConstraintRatio = accumarray(model.Elements.GroupID, ...
    memberConstraintRatio, [nGroup, 1], @max, 0);

groupCriticalElement = zeros(nGroup, 1);
groupCriticalMode = strings(nGroup, 1);
groupCriticalCase = nan(nGroup, 1);
groupCriticalAngleDeg = nan(nGroup, 1);
groupLoadCriticalElement = zeros(nGroup, 1);
groupLoadCriticalMode = strings(nGroup, 1);
groupLoadCriticalCase = nan(nGroup, 1);
groupLoadCriticalAngleDeg = nan(nGroup, 1);
groupGoverningConstraint = strings(nGroup, 1);
for group = 1:nGroup
    elements = find(model.Elements.GroupID == group);
    [~, localIndex] = max(memberMaximum(elements));
    elementID = elements(localIndex);
    groupCriticalElement(group) = elementID;
    groupCriticalMode(group) = memberCriticalMode(elementID);
    groupCriticalCase(group) = memberCriticalCase(elementID);
    groupCriticalAngleDeg(group) = memberCriticalAngleDeg(elementID);

    [~, localLoadIndex] = max(memberLoadMaximum(elements));
    loadElementID = elements(localLoadIndex);
    groupLoadCriticalElement(group) = loadElementID;
    groupLoadCriticalMode(group) = memberLoadMode(loadElementID);
    groupLoadCriticalCase(group) = memberLoadCase(loadElementID);
    groupLoadCriticalAngleDeg(group) = memberLoadAngleDeg(loadElementID);

    [~, constraintLocalIndex] = max(memberConstraintRatio(elements));
    groupGoverningConstraint(group) = ...
        memberGoverningConstraint(elements(constraintLocalIndex));
end

baseReaction = table((1:nCombination).', loadCaseIndex, ...
    angleDegByCombination, baseForce(:, 1), baseForce(:, 2), ...
    baseForce(:, 3), baseMoment(:, 1), baseMoment(:, 2), ...
    baseMoment(:, 3), forceResidualNorm, momentResidualNorm, ...
    relativeForceResidual, relativeMomentResidual, ...
    relativeEquilibriumResidual, ...
    'VariableNames', {'Combination', 'LoadCase', 'Angle_deg', ...
    'Fx_N', 'Fy_N', 'Fz_N', 'Mx_Nmm', 'My_Nmm', 'Mz_Nmm', ...
    'ForceResidualNorm_N', 'MomentResidualNorm_Nmm', ...
    'RelativeForceResidual', 'RelativeMomentResidual', ...
    'RelativeEquilibriumResidual'});

[maximumUtilization, criticalElement] = max(memberMaximum);
critical = makeCriticalRecord(criticalElement, memberCriticalCase, ...
    memberCriticalAngleDeg, memberCriticalMode, model);
critical.Utilization = maximumUtilization;

[maximumLoadUtilization, criticalLoadElement] = max(memberLoadMaximum);
criticalLoad = makeCriticalRecord(criticalLoadElement, memberLoadCase, ...
    memberLoadAngleDeg, memberLoadMode, model);
criticalLoad.Utilization = maximumLoadUtilization;

[maximumDoverTRatio, criticalDoverTElement] = max(memberDoverT);
maximumConstraintRatio = max(maximumUtilization ...
    / cfg.Design.UtilizationTarget, maximumDoverTRatio);
maximumConstraintRatio = max([maximumConstraintRatio, ...
    fatigue.MaximumDamage / cfg.Fatigue.AllowableDamage, ...
    displacementConstraintRatio, modal.ConstraintRatio]);
if maximumDoverTRatio > maximumUtilization ...
        / cfg.Design.UtilizationTarget
    governing.Name = 'D-over-t-code';
    governing.Ratio = maximumDoverTRatio;
    governing.ElementID = criticalDoverTElement;
    governing.OriginalElementID = ...
        model.Elements.OriginalElementID(criticalDoverTElement);
    governing.GroupID = model.Elements.GroupID(criticalDoverTElement);
    governing.LoadCase = NaN;
    governing.AngleDeg = NaN;
else
    governing.Name = critical.Mode;
    governing.Ratio = maximumUtilization ...
        / cfg.Design.UtilizationTarget;
    governing.ElementID = critical.ElementID;
    governing.OriginalElementID = critical.OriginalElementID;
    governing.GroupID = critical.GroupID;
    governing.LoadCase = critical.LoadCase;
    governing.AngleDeg = critical.AngleDeg;
end

globalRatios = [fatigue.MaximumDamage / cfg.Fatigue.AllowableDamage, ...
    displacementConstraintRatio, modal.ConstraintRatio];
[globalMaximum, globalIndex] = max(globalRatios);
if globalMaximum >= governing.Ratio
    globalNames = {'fatigue', 'top-displacement-linear-screen', ...
        'frequency-robust'};
    governing.Name = globalNames{globalIndex};
    governing.Ratio = globalMaximum;
    if globalIndex == 1
        governing.ElementID = fatigue.CriticalElement;
        governing.OriginalElementID = fatigue.CriticalOriginalElement;
        governing.GroupID = model.Elements.GroupID(fatigue.CriticalElement);
        governing.AngleDeg = fatigue.CriticalAngleDeg;
    else
        governing.ElementID = NaN;
        governing.OriginalElementID = NaN;
        governing.GroupID = NaN;
        governing.AngleDeg = NaN;
    end
    governing.LoadCase = NaN;
end

elementSectionID = sectionID(model.Elements.GroupID);
memberTable = model.Elements;
memberTable.SectionID = elementSectionID;
memberTable.D_mm = sections.D_mm(elementSectionID);
memberTable.T_mm = sections.T_mm(elementSectionID);
memberTable.SectionType = sections.SectionType(elementSectionID);
memberTable.SectionLibraryMode = sections.LibraryMode(elementSectionID);
memberTable.MaxUtilization = memberMaximum;
memberTable.StrengthUtilization = memberStrength;
memberTable.StrengthCriticalLoadCase = strengthCase;
memberTable.StrengthCriticalAngle_deg = ...
    vectorAngles(strengthAngle, anglesRad);
memberTable.StrengthCriticalAxialForce_N = strengthData(:, 1);
memberTable.StrengthCriticalCompressionForce_N = strengthData(:, 2);
memberTable.StrengthCriticalBendingMoment_Nmm = strengthData(:, 3);
memberTable.StrengthCriticalStress_MPa = strengthData(:, 4);
memberTable.StrengthCriticalEquivalentStressUpperBound_MPa = strengthData(:,7);
memberTable.StrengthCriticalShearStressUpperBound_MPa = strengthData(:,8);
memberTable.StrengthCriticalMomentLocation_mm = strengthData(:,9);
memberTable.StrengthCriticalEndBendingMoment_Nmm = strengthData(:,10);
memberTable.StabilityUtilization = memberStability;
memberTable.StabilityCriticalLoadCase = stabilityCase;
memberTable.StabilityCriticalAngle_deg = ...
    vectorAngles(stabilityAngle, anglesRad);
memberTable.StabilityCriticalAxialForce_N = stabilityData(:, 1);
memberTable.StabilityCriticalCompressionForce_N = stabilityData(:, 2);
memberTable.StabilityCriticalBendingMoment_Nmm = stabilityData(:, 3);
memberTable.StabilityCriticalStress_MPa = stabilityData(:, 4);
memberTable.StabilityCriticalMomentLocation_mm = stabilityData(:,9);
memberTable.StabilityCriticalEndBendingMoment_Nmm = stabilityData(:,10);
memberTable.SlendernessUtilization = memberSlenderness;
memberTable.DoverTLimitRatio = memberDoverT;
memberTable.DoverTCodeLimit = memberDoverTCodeLimit;
memberTable.DoverTLibraryBoundRatio = memberDoverTLibrary;
memberTable.MaxConstraintRatio = memberConstraintRatio;
memberTable.GoverningConstraint = memberGoverningConstraint;
memberTable.CriticalLoadCase = memberCriticalCase;
memberTable.CriticalAngle_deg = memberCriticalAngleDeg;
memberTable.CriticalMode = memberCriticalMode;
memberTable.CriticalAxialForce_N = memberCriticalData(:, 1);
memberTable.CriticalCompressionForce_N = memberCriticalData(:, 2);
memberTable.CriticalBendingMoment_Nmm = memberCriticalData(:, 3);
memberTable.CriticalStress_MPa = memberCriticalData(:, 4);
memberTable.Slenderness = memberLambda;
memberTable.StabilityPhi = memberPhi;
memberTable.LoadResponseUtilization = memberLoadMaximum;
memberTable.LoadResponseCriticalLoadCase = memberLoadCase;
memberTable.LoadResponseCriticalAngle_deg = memberLoadAngleDeg;
memberTable.LoadResponseCriticalMode = memberLoadMode;
memberTable.LoadResponseAxialForce_N = memberLoadData(:, 1);
memberTable.LoadResponseCompressionForce_N = memberLoadData(:, 2);
memberTable.LoadResponseBendingMoment_Nmm = memberLoadData(:, 3);
memberTable.LoadResponseStress_MPa = memberLoadData(:, 4);
memberTable.FatigueDamageMy = fatigue.MemberWorstDamageMy;
memberTable.FatigueDamageMz = fatigue.MemberDamageMz;
memberTable.FatigueDamageTotal = fatigue.MemberTotalDamage;
memberTable.FatigueCriticalMyAngle_deg = ...
    fatigue.MemberCriticalMyAngle_deg;

fatigueMap = {'MemberMyDamageAtCriticalSite','FatigueMyDamageAtCriticalSite'; ...
    'MemberMzDamageAtCriticalSite','FatigueMzDamageAtCriticalSite'; ...
    'MemberCriticalCombinationAngle_deg','FatigueCriticalCombinationAngle_deg'; ...
    'MemberCriticalFibreAngle_deg','FatigueCriticalFibreAngle_deg'; ...
    'MemberCriticalStationFraction','FatigueCriticalStationFraction'};
for iField=1:size(fatigueMap,1)
    if isfield(fatigue,fatigueMap{iField,1})
        memberTable.(fatigueMap{iField,2})=fatigue.(fatigueMap{iField,1});
    end
end

groupTable = model.Groups;
groupTable.SectionID = sectionID;
groupTable.D_mm = sections.D_mm(sectionID);
groupTable.T_mm = sections.T_mm(sectionID);
groupTable.SectionType = sections.SectionType(sectionID);
groupTable.SectionLibraryMode = sections.LibraryMode(sectionID);
groupTable.MaxUtilization = groupMaximum;
groupTable.StrengthUtilization = groupStrength;
groupTable.StabilityUtilization = groupStability;
groupTable.SlendernessUtilization = groupSlenderness;
groupTable.DoverTLimitRatio = groupDoverT;
groupTable.DoverTLibraryBoundRatio = groupDoverTLibrary;
groupTable.MaxConstraintRatio = groupConstraintRatio;
groupTable.GoverningConstraint = groupGoverningConstraint;
groupTable.CriticalElement = groupCriticalElement;
groupTable.CriticalLoadCase = groupCriticalCase;
groupTable.CriticalAngle_deg = groupCriticalAngleDeg;
groupTable.CriticalMode = groupCriticalMode;
groupTable.LoadResponseCriticalElement = groupLoadCriticalElement;
groupTable.LoadResponseCriticalLoadCase = groupLoadCriticalCase;
groupTable.LoadResponseCriticalAngle_deg = groupLoadCriticalAngleDeg;
groupTable.LoadResponseCriticalMode = groupLoadCriticalMode;
groupTable.FatigueDamage = fatigue.GroupDamage;

envelope.MaxUtilization = maximumUtilization;
envelope.MaxLoadResponseUtilization = maximumLoadUtilization;
envelope.MaxDoverTRatio = maximumDoverTRatio;
envelope.MaxDoverTLibraryBoundRatio = max(memberDoverTLibrary);
envelope.MaxConstraintRatio = maximumConstraintRatio;
envelope.MaxFatigueDamage = fatigue.MaximumDamage;
envelope.FatigueEvaluated = fatigue.Evaluated;
envelope.Fatigue = fatigue;
envelope.Modal = modal;
envelope.DisplacementConstraintRatio = displacementConstraintRatio;
envelope.Critical = critical;
envelope.CriticalLoadResponse = criticalLoad;
envelope.GoverningConstraint = governing;
envelope.GroupTable = groupTable;
envelope.MemberTable = memberTable;
envelope.TopDisplacement = topDisplacement;
baseReaction.ForceNormalizationScale_N=forceScale;
baseReaction.MomentNormalizationScale_Nmm=momentScale;
envelope.BaseReaction = baseReaction;
envelope.ModelVersion=cfg.Version;
envelope.MemberForceCheck=cfg.Analysis.MemberForceCheck;
envelope.LoadBatchSize=batchSize;
envelope.AngularContinuousCertified=false;
envelope.EquilibriumNormalization='sum of absolute nodal contributions and characteristic-length force scale';
envelope.SolveResidualDefinition=solveAudit.ResidualDefinition;
envelope.MaximumEquilibriumResidual = maximumEquilibriumResidual;
envelope.MaximumForceEquilibriumResidual = max(relativeForceResidual);
envelope.MaximumMomentEquilibriumResidual = max(relativeMomentResidual);
envelope.CriticalEquilibriumCombination = criticalEquilibriumCombination;
envelope.CriticalEquilibriumLoadCase = ...
    loadCaseIndex(criticalEquilibriumCombination);
envelope.CriticalEquilibriumAngleDeg = rad2deg(anglesRad( ...
    angleIndex(criticalEquilibriumCombination)));
envelope.MaximumReducedSolveResidual = maximumReducedSolveResidual;
envelope.IterativeRefinements = iterativeRefinements;
envelope.ActiveReducedDofCount = ...
    system.DofAudit.ActiveReducedDofCount;
envelope.InactiveReducedDofCount = ...
    system.DofAudit.InactiveReducedDofCount;
envelope.MaximumStiffnessEntry = ...
    system.DofAudit.MaximumStiffnessEntry;
envelope.ZeroStiffnessThreshold = ...
    system.DofAudit.ZeroStiffnessThreshold;
envelope.ZeroStiffnessRelativeTolerance = ...
    system.DofAudit.ZeroStiffnessRelativeTolerance;
envelope.MinimumActiveDiagonalRatio = ...
    system.DofAudit.MinimumActiveDiagonalRatio;
envelope.MaximumInactiveStiffnessRowRatio = ...
    system.DofAudit.MaximumInactiveStiffnessRowRatio;
envelope.MaximumTopHorizontalDisplacement_mm = max(topHorizontal);
envelope.AnglesDeg = rad2deg(anglesRad(:));
envelope.ConditionEstimate = system.ConditionEstimate;
if cfg.Analysis.StoreAllDisplacements
    envelope.FullDisplacements = fullDisplacements;
end


function data = responseAt(check, combination)

data = [check.AxialForce_N(combination), ...
    check.CompressionForce_N(combination), ...
    check.BendingMoment_Nmm(combination), ...
    check.Stress_MPa(combination), check.Lambda, check.Phi, ...
    check.EquivalentStressUpperBound_MPa(combination), ...
    check.ShearStressUpperBound_MPa(combination), ...
    check.BendingCriticalLocation_mm(combination), ...
    check.EndBendingMoment_Nmm(combination)];

end

end


function angleDeg = angleFromIndex(index, anglesRad)

if isnan(index)
    angleDeg = NaN;
else
    angleDeg = rad2deg(anglesRad(index));
end

end


function angleDeg = vectorAngles(index, anglesRad)

angleDeg = nan(size(index));
valid = ~isnan(index);
if any(valid)
    angleDeg(valid) = rad2deg(anglesRad(index(valid)));
end

end


function critical = makeCriticalRecord(elementID, loadCase, angleDeg, ...
    mode, model)

critical.LoadCase = loadCase(elementID);
critical.AngleDeg = angleDeg(elementID);
critical.ElementID = elementID;
critical.OriginalElementID = ...
    model.Elements.OriginalElementID(elementID);
critical.GroupID = model.Elements.GroupID(elementID);
critical.Mode = char(mode(elementID));

end
