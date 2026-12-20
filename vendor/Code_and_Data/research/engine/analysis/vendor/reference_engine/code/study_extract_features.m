function features=study_extract_features(caseFile,phase)


P=study_paths();cases=readtable(caseFile,TextType='string');rows={};failed=strings(0,1);
for i=1:height(cases)
    c=cases(i,:);file=fullfile(P.Results,phase,char(c.CaseID),'fixed_result.mat');
    if ~isfile(file),failed(end+1)=c.CaseID;continue;end
    A=load(file,'cfg','model','sections','sectionIDs','envelope','row');
    if ~isfield(A,'model')||isempty(A.model)||~isfield(A,'envelope')||isempty(A.envelope),failed(end+1)=c.CaseID;continue;end
    m=A.model;s=A.sections;cfg=A.cfg;M=A.envelope.MemberTable;
    B=study_slenderness_bound(m,s,cfg);sid=A.sectionIDs(m.Elements.GroupID);
    K=repmat(cfg.Design.EffectiveLengthFactorBrace,height(M),1);
    K(M.MemberClass==1)=cfg.Design.EffectiveLengthFactorLeg;
    NE=pi^2*cfg.Material.E*s.I_mm4(sid)./(K.*M.Length_mm).^2;
    compressionRatio=M.StabilityCriticalCompressionForce_N./NE;
    delta=m.Nodes(M.NodeJ,:)-m.Nodes(M.NodeI,:);horizontalFraction=hypot(delta(:,1),delta(:,2))./M.Length_mm;
    qPerp=cfg.Material.Density*cfg.Material.Gravity*s.Area_mm2(sid).*horizontalFraction;
    piG=qPerp.*M.Length_mm.^2./(8*s.W_mm3(sid).*s.FDesign_MPa(sid));
    refMass=lt_compute_mass(m,s,A.sectionIDs,cfg.Material);
    rows{end+1}=table(c.CaseID,c.FamilyID,c.Split,c.Topology,c.Edge,c.Nseg,c.Db_mm,c.Eta, ...
        B.MassCatalogueAccepted_kg,B.MassContinuousAccepted_kg,B.OtherContinuousMass_kg/B.MassContinuous_kg, ...
        refMass,max(compressionRatio),max(piG), ...
        max(M.StrengthUtilization),A.envelope.MaxFatigueDamage, ...
        A.envelope.MaximumTopHorizontalDisplacement_mm/cfg.Design.TopDisplacementLimit, ...
        A.row.EnvelopeSeconds,A.row.DiagnosticSeconds, ...
        'VariableNames',{'CaseID','FamilyID','Split','Topology','Edge','Nseg','Db_mm','Eta', ...
        'SlendernessCatalogueLB_kg','SlendernessContinuousLB_kg','OtherLBShare', ...
        'CommonReferenceMass_kg','CompressionEulerRatio','GravityBendingScale', ...
        'CommonReferenceStrength','CommonReferenceFatigue','CommonReferenceDriftRatio', ...
        'FeatureEnvelopeSeconds','FeatureDiagnosticSeconds'});
end
if isempty(rows),features=table();else,features=vertcat(rows{:});end
writetable(features,fullfile(P.Results,phase,'reference_features.csv'));
failures=table(failed,repmat("reference-response-unavailable",numel(failed),1),'VariableNames',{'CaseID','Status'});
writetable(failures,fullfile(P.Results,phase,'feature_failures.csv'));
end
