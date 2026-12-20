function B=analysis_certified_bound(model,sections,cfg,acceptanceTolerance)





if nargin<4,acceptanceTolerance=cfg.Optimization.GrowTolerance;end
validateattributes(acceptanceTolerance,{'numeric'},{'real','scalar','finite','nonnegative'});
validateattributes(cfg.Design.UtilizationTarget,{'numeric'},{'real','scalar','finite','positive','<=',1});
validateattributes(cfg.Material.Density,{'numeric'},{'real','scalar','finite','positive'});
ratioSlack=1e-12;threshold=(1+acceptanceTolerance)+ratioSlack;
n=height(model.Groups);ne=height(model.Elements);ns=height(sections);
assert(ns>0&&n>0&&ne>0,'Nonempty geometry and catalogue required.');
assert(all(isfinite(sections.Area_mm2)&sections.Area_mm2>0));
assert(all(isfinite(sections.RadiusGyration_mm)&sections.RadiusGyration_mm>0));
assert(all(isfinite(model.Elements.Length_mm)&model.Elements.Length_mm>0));
assert(all(model.Elements.GroupID>=1&model.Elements.GroupID<=n));
memberK=repmat(cfg.Design.EffectiveLengthFactorBrace,ne,1);
memberLimit=repmat(cfg.Design.BraceSlendernessLimit,ne,1);
leg=model.Elements.MemberClass==1;
memberK(leg)=cfg.Design.EffectiveLengthFactorLeg;
memberLimit(leg)=cfg.Design.LegSlendernessLimit;
assert(all(isfinite(memberK)&memberK>0&isfinite(memberLimit)&memberLimit>0));
sectionRows=nan(n,1);catalogueIDs=nan(n,1);eligibleCounts=zeros(n,1);
exactCounts=zeros(n,1);selectedRatio=nan(n,1);groupMass=inf(n,1);
groupLength=zeros(n,1);minimumArea=nan(n,1);allExactContained=true;
for g=1:n
    e=find(model.Elements.GroupID==g);assert(~isempty(e));
    actualLength=sum(model.Elements.Length_mm(e));
    if ismember('TotalMemberLength_mm',model.Groups.Properties.VariableNames)
        groupLength(g)=model.Groups.TotalMemberLength_mm(g);
        assert(abs(groupLength(g)-actualLength)<=1e-12*max(1,actualLength), ...
            'Cached group length differs from the actual objective geometry.');
    else,groupLength(g)=actualLength;end


    lambda=(memberK(e).*model.Elements.Length_mm(e))./sections.RadiusGyration_mm.';
    slenderness=lambda./memberLimit(e);
    ratio=max(slenderness,[],1)/cfg.Design.UtilizationTarget;
    exact=ratio<=1+acceptanceTolerance;relaxed=ratio<=threshold;
    allExactContained=allExactContained&&all(~exact|relaxed);
    exactCounts(g)=sum(exact);eligibleCounts(g)=sum(relaxed);
    eligible=find(relaxed);
    if isempty(eligible),continue,end
    [minimumArea(g),j]=min(sections.Area_mm2(eligible));sectionRows(g)=eligible(j);
    if ismember('ID',sections.Properties.VariableNames),catalogueIDs(g)=sections.ID(sectionRows(g));
    else,catalogueIDs(g)=sectionRows(g);end
    selectedRatio(g)=ratio(sectionRows(g));
    groupMass(g)=cfg.Material.Density*minimumArea(g)*groupLength(g);
end
possible=all(isfinite(sectionRows));rawMass=sum(groupMass);


if possible,massGuard=1e-12*max(1,rawMass);massBound=max(0,rawMass-massGuard);
else,massGuard=0;massBound=Inf;end
B=struct('MassLowerBound_kg',massBound,'RawRelaxedCatalogueMinimum_kg',rawMass, ...
    'MassComparisonGuard_kg',massGuard,'AcceptanceTolerance',acceptanceTolerance, ...
    'RatioRelaxation',ratioSlack,'RelaxedThreshold',threshold, ...
    'RelaxedCataloguePossible',possible,'SectionRows',sectionRows,'CatalogueIDs',catalogueIDs, ...
    'EligibleCounts',eligibleCounts,'ExactAcceptedCounts',exactCounts, ...
    'SelectedGroupRatio',selectedRatio,'GroupMinimumArea_mm2',minimumArea, ...
    'GroupMassLowerBound_kg',groupMass,'ObjectiveGroupLength_mm',groupLength, ...
    'ExactPredicateContained',allExactContained);
B.Scope=['Fixed geometry, group-sharing, positive member-mass objective and supplied catalogue; ', ...
    'unconditional member slenderness constraint only. Relaxation enlarges the accepted set; ', ...
    'other strength, stability, D/t-code, fatigue, displacement and directional conditions are omitted. ', ...
    'Not a feasible design, a continuous-angle certificate or a physical capacity bound.'];
B.PredicateOrder='max_members(((K*L)/r)/limit)/UtilizationTarget <= 1 + acceptanceTolerance + 1e-12';
B.MassGuardMeaning='Explicit conservative comparison margin; not a rigorously enclosed error bound for geometry, FE response or measurements.';
assert(allExactContained);
end
