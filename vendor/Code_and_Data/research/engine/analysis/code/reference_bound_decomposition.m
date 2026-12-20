function [C,G,M]=reference_bound_decomposition()


P=reference_paths();out=fullfile(P.Results,'bound_decomposition_initial');if ~isfolder(out),mkdir(out);end
planFile=fullfile(P.Config,'mechanism_analysis_plan_initial.json');plan=jsondecode(fileread(planFile));
input=fullfile(P.Data,'baseline','results','confirmatory_initial','case_comparison.csv');
Q=readtable(input,TextType='string');assert(height(Q)==80&&numel(unique(Q.CaseID))==80);
[sourceSHA,sourceManifest]=study_source_signature();
signature=study_sha256(jsonencode(struct('Input',study_sha256(input,true), ...
 'Plan',study_sha256(planFile,true),'Code',study_sha256([mfilename('fullpath') '.m'],true), ...
 'Baseline',study_sha256(fullfile(P.Config,'baseline_provenance.json'),true),'Source',sourceSHA)));
done=fullfile(out,'complete.mat');
if isfile(done)
 A=load(done,'signature','C','G','M','outputManifest');assert(strcmp(signature,A.signature),'Response:BoundCacheChanged','Use a new output folder if the analysis inputs change.');
 protocol_manifest([],A.outputManifest);
 C=A.C;G=A.G;M=A.M;return
end
cases=cell(height(Q),1);groups=cell(height(Q),1);members=cell(height(Q),1);
for i=1:height(Q)
 cfg=study_case_config(Q(i,:),1);model=lt_build_model(cfg);sec=lt_section_library(cfg);
 B=analysis_certified_bound(model,sec,cfg,cfg.Optimization.GrowTolerance);
 e=model.Elements;g=model.Groups;n=height(e);ng=height(g);
 K=repmat(cfg.Design.EffectiveLengthFactorBrace,n,1);lam=repmat(cfg.Design.BraceSlendernessLimit,n,1);
 legs=e.MemberClass==1;K(legs)=cfg.Design.EffectiveLengthFactorLeg;lam(legs)=cfg.Design.LegSlendernessLimit;
 tau=B.RelaxedThreshold;u=cfg.Design.UtilizationTarget;rho=cfg.Material.Density;
 chi=1-2/cfg.Section.MaxDoverT;coef=4*pi*(1-chi^2)/(1+chi^2);
 r=K.*e.Length_mm./lam/u/tau;
 individual=rho*coef*e.Length_mm.*r.^2;
 req=accumarray(e.GroupID,r,[ng 1],@max);
 independentGroup=accumarray(e.GroupID,individual,[ng 1],@sum);
 continuousGroup=rho*coef*g.TotalMemberLength_mm.*req.^2;
 grouping=continuousGroup-independentGroup;
 catalogue=B.GroupMassLowerBound_kg-continuousGroup;
 raw=B.RawRelaxedCatalogueMinimum_kg;upper=Q.BestMass_kg(i);residual=upper-raw;
 assert(all(grouping>=-1e-10*max(1,raw))&&all(catalogue>=-1e-10*max(1,raw)),'Response:NegativeRelaxation','Nested relaxation must not increase its lower bound.');
 baselineError=abs(B.MassLowerBound_kg-Q.CatalogueLB_kg(i))/max(1,Q.CatalogueLB_kg(i));
 closure=abs(sum(individual)+sum(grouping)+sum(catalogue)+residual-upper)/max(1,upper);
 assert(baselineError<plan.M1.Checks.CatalogueBaselineRelativeTolerance&&closure<plan.M1.Checks.MassRelativeClosureTolerance);

 independentCatalogue=zeros(n,1);
 for j=1:n
  ok=(((K(j)*e.Length_mm(j))./sec.RadiusGyration_mm)/lam(j))/u<=tau;
  assert(any(ok));independentCatalogue(j)=rho*e.Length_mm(j)*min(sec.Area_mm2(ok));
 end
 groupCatalogueFromMembers=accumarray(e.GroupID,independentCatalogue,[ng 1],@sum);
 assert(sum(groupCatalogueFromMembers)<=raw+1e-10*max(1,raw));
 classCont=accumarray(e.MemberClass,individual,[3 1],@sum,0);
 classCat=accumarray(g.MemberClass,B.GroupMassLowerBound_kg,[3 1],@sum,0);
 scaledClosure=0;
 for scale=[.8 1.2]
  scaled=rho*coef*(e.Length_mm*scale).*(K.*e.Length_mm*scale./lam/u/tau).^2;
  scaledClosure=max(scaledClosure,abs(sum(scaled)/sum(individual)-scale^3));
 end
 assert(scaledClosure<1e-12,'Response:CubicScaling','Homothetic continuous identity failed.');
 cases{i}=table(Q.CaseID(i),Q.FamilyID(i),Q.Topology(i),Q.Edge(i),Q.Nseg(i),Q.Db_mm(i),Q.Eta(i), ...
 n,ng,sum(e.Length_mm),sum(individual),sum(grouping),sum(catalogue),raw,B.MassLowerBound_kg, ...
 B.MassComparisonGuard_kg,upper,residual,sum(independentCatalogue), ...
 classCont(1),classCont(2),classCont(3),classCat(1),classCat(2),classCat(3), ...
 baselineError,closure,scaledClosure,coef,tau, ...
 'VariableNames',{'CaseID','FamilyID','Topology','Edge','Nseg','Db_mm','Eta','Members','Groups','TotalLength_mm', ...
 'IndependentContinuous_kg','GroupingIncrement_kg','CatalogueIncrement_kg','RawCatalogue_kg','GuardedCatalogue_kg', ...
 'MassGuard_kg','ObservedUpper_kg','UpperMinusRawBound_kg','IndependentCatalogue_kg', ...
 'LegIndependentContinuous_kg','DiagonalIndependentContinuous_kg','CrossbarIndependentContinuous_kg', ...
 'LegCatalogue_kg','DiagonalCatalogue_kg','CrossbarCatalogue_kg','BaselineBoundRelativeError','MassClosureRelativeError', ...
 'HomotheticScalingAbsoluteError','CHSAreaRadiusCoefficient','RelaxedThreshold'});
 groups{i}=table(repmat(Q.CaseID(i),ng,1),g.GroupID,g.Panel,g.MemberClass,g.TotalMemberLength_mm, ...
 g.MaximumMemberLength_mm,req,independentGroup,continuousGroup,grouping,catalogue,B.GroupMassLowerBound_kg, ...
 groupCatalogueFromMembers,B.SectionRows, ...
 'VariableNames',{'CaseID','GroupID','Panel','MemberClass','TotalLength_mm','MaximumMemberLength_mm', ...
 'RequiredRadius_mm','IndependentContinuous_kg','GroupedContinuous_kg','GroupingIncrement_kg', ...
 'CatalogueIncrement_kg','GroupedCatalogue_kg','IndependentCatalogue_kg','SelectedCatalogueRow'});
 members{i}=table(repmat(Q.CaseID(i),n,1),e.ElementID,e.GroupID,e.Panel,e.MemberClass,e.Length_mm,K,lam,r, ...
 individual,independentCatalogue, ...
 'VariableNames',{'CaseID','ElementID','GroupID','Panel','MemberClass','Length_mm','EffectiveLengthFactor', ...
 'SlendernessLimit','RequiredRadius_mm','IndependentContinuous_kg','IndependentCatalogue_kg'});
 fprintf('Bound decomposition %d/80: %s, group increment %.6g kg\n',i,Q.CaseID(i),sum(grouping));
end
C=vertcat(cases{:});G=vertcat(groups{:});M=vertcat(members{:});
writetable(C,fullfile(out,'case_components.csv'));writetable(G,fullfile(out,'group_components.csv'));writetable(M,fullfile(out,'member_components.csv'));
assert(strcmp(sourceSHA,study_source_signature()),'Response:SourcesChangedDuringAnalysis','Numerical sources changed during this analysis.');
outputManifest=protocol_manifest({fullfile(out,'case_components.csv'),fullfile(out,'group_components.csv'),fullfile(out,'member_components.csv')});
save(done,'C','G','M','signature','plan','sourceSHA','sourceManifest','outputManifest');
fid=fopen(fullfile(out,'completion.json'),'w');cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(struct('Signature',signature,'Cases',height(C),'Groups',height(G),'Members',height(M), ...
 'AllChecksPass',true,'MaxBaselineRelativeError',max(C.BaselineBoundRelativeError), ...
 'MaxMassClosureRelativeError',max(C.MassClosureRelativeError),'PostEvaluation',true, ...
 'MassUnit','kg'),PrettyPrint=true));
end
