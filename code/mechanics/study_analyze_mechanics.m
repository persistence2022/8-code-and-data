function receipt=study_analyze_mechanics(stageRoot,source,out)
if nargin<3,out=source;end
if ~isfolder(out),mkdir(out);end
files=dir(fullfile(source,'*.mat')); paths=arrayfun(@(x)fullfile(x.folder,x.name),files,'UniformOutput',false);
paths=[paths(:).',{fullfile(source,'states.csv')}];
paths{end+1}=fullfile(source,'path_index.csv');
inputRecords=computation_inputs(stageRoot,paths,false);

T=readtable(fullfile(source,'states.csv'),'TextType','string');cfg=jsondecode(fileread(fullfile(stageRoot,'code','mechanics','study_mechanics_config.json')));
interactions={};controls={};monotonic={};mesh={};pathModes={};pathOverlap={};shape={};
for id=string(cfg.PrimaryCases(:)).'
 for angle=cfg.PrimaryDirectionsDeg(:).'
  A=T(T.CaseID==id & T.AngleDeg==angle & T.Group=="primary",:);grid=cfg.PhysicalGrid_kNm(:).';
  for field=["own" "P0"]
   B=A(A.ForceField==field,:);
   for i=1:numel(grid)-1
    for j=1:numel(grid)-1
     ij=[i j;i+1 j;i j+1;i+1 j+1];y=zeros(4,1);
     for k=1:4,q=pick(B,grid(ij(k,1)),grid(ij(k,2)));y(k)=log(q.ExactLowerFactor);end
     mixed=y(4)-y(2)-y(3)+y(1);interactions(end+1,:)={char(id),angle,char(field),grid(i),grid(i+1),grid(j),grid(j+1),mixed,expm1(mixed)};
    end
   end
  end
  for k2=grid
   for k3=grid
    own=pick(A(A.ForceField=="own",:),k2,k3);p0=pick(A(A.ForceField=="P0",:),k2,k3);
    controls(end+1,:)={char(id),angle,k2,k3,own.ExactLowerFactor,p0.ExactLowerFactor,...
     (own.ExactLowerFactor-p0.ExactLowerFactor)/p0.ExactLowerFactor,p0.OwnToAppliedForceRelativeDifference,...
     own.ExactDominantClass,p0.ExactDominantClass,own.ExactGlobalM2Fraction,p0.ExactGlobalM2Fraction};
   end
  end
  B=A(A.ForceField=="P0",:);
  for axis=2:3
   for fixed=grid
    if axis==2,Q=sortrows(B(B.K3_kNm==fixed,:),'K2_kNm');else,Q=sortrows(B(B.K2_kNm==fixed,:),'K3_kNm');end
    for j=1:height(Q)-1
     gap=Q.ExactLowerFactor(j+1)-Q.ExactUpperFactor(j);violation=Q.ExactUpperFactor(j+1)<Q.ExactLowerFactor(j);
     assert(~violation,'study:FixedForceMonotonicity','Separated brackets violate positive-spring monotonicity.');
     monotonic(end+1,:)={char(id),angle,axis,fixed,Q.Key(j),Q.Key(j+1),gap,gap>=0,violation};
    end
   end
  end
  for field=["own" "P0"]
   a=pick(A(A.ForceField==field,:),2500,2500);b=T(T.CaseID==id & T.AngleDeg==angle & T.Group=="mesh" & T.ForceField==field,:);
   assert(height(b)==1);mesh(end+1,:)={char(id),angle,char(field),a.ExactLowerFactor,b.ExactLowerFactor,...
    (b.ExactLowerFactor-a.ExactLowerFactor)/a.ExactLowerFactor,a.RitzRelativeDifference,b.RitzRelativeDifference};
  end
 end
end
I=cell2table(interactions,'VariableNames',{'CaseID','AngleDeg','ForceField','K2Low','K2High','K3Low','K3High','MixedLogDifference','MultiplicativeInteraction'});
F=cell2table(controls,'VariableNames',{'CaseID','AngleDeg','K2_kNm','K3_kNm','OwnFactor','P0Factor','OwnRelativeToP0','OwnToP0ForceNormDifference','OwnClass','P0Class','OwnM2Fraction','P0M2Fraction'});
N=cell2table(monotonic,'VariableNames',{'CaseID','AngleDeg','VaryingAxis','OtherAxisStiffness','PreviousKey','NextKey','SeparatedBracketGap','CertifiedNondecreasing','Violation'});
M=cell2table(mesh,'VariableNames',{'CaseID','AngleDeg','ForceField','N4ExactLower','N8ExactLower','RelativeMeshDifference','N4RitzRelativeDifference','N8RitzRelativeDifference'});
writetable(I,fullfile(out,'interaction_rectangles.csv'));writetable(F,fullfile(out,'own_vs_fixed_force.csv'));
writetable(N,fullfile(out,'fixed_force_monotonicity.csv'));writetable(M,fullfile(out,'mesh_checks.csv'));
P=readtable(fullfile(source,'path_index.csv'),'TextType','string');permutations=perms(1:cfg.SpectralModes);
for id=string(cfg.PrimaryCases(:)).'
 for angle=cfg.PrimaryDirectionsDeg(:).'
  Q=sortrows(P(P.CaseID==id & P.AngleDeg==angle,:),'PathIndex');previous=[];order=1:cfg.SpectralModes;
  for j=1:height(Q)
   a=load(fullfile(source,[char(Q.Key(j)) '.mat']),'bundle');s=a.bundle.Spectrum;
   if ~isempty(previous)
    mac=abs(previous.ModeSignatures(:,oldOrder).'*s.ModeSignatures).^2;
    scores=zeros(size(permutations,1),1);
    for k=1:size(permutations,1),scores(k)=sum(mac(sub2ind(size(mac),1:cfg.SpectralModes,permutations(k,:))));end
    [~,best]=max(scores);order=permutations(best,:);newFirstLabel=find(order==1);
    matchedMAC=mac(newFirstLabel,1);gap0=(previous.Factors(2)-previous.Factors(1))/previous.Factors(1);gap1=(s.Factors(2)-s.Factors(1))/s.Factors(1);
    [u,~]=qr(previous.ModeSignatures(:,1:2),0);[w,~]=qr(s.ModeSignatures(:,1:2),0);cc=svd(u.'*w);
    nearCluster=min(gap0,gap1)<cfg.ModalClusterRelativeGap;
    pathOverlap(end+1,:)={char(id),angle,Q.PathIndex(j-1),Q.PathIndex(j),Q.K3_kNm(j-1),Q.K3_kNm(j),...
     mac(find(oldOrder==1),1),matchedMAC,min(cc)^2,gap0,gap1,nearCluster,newFirstLabel,matchedMAC<cfg.IsolatedBranchMACThreshold};
   end
   for rank=1:numel(s.Factors)
    label=find(order==rank);pathModes(end+1,:)={char(id),angle,Q.PathIndex(j),Q.K3_kNm(j),rank,label,s.Factors(rank),s.DominantMember(rank),...
     s.DominantClass(rank),s.GlobalM2BendingFraction(rank),s.DominantMemberFraction(rank),s.ClassBendingFraction(1,rank),s.ClassBendingFraction(2,rank),s.ClassBendingFraction(3,rank)};
   end
   previous=s;oldOrder=order;
  end
 end
end
L=cell2table(pathModes,'VariableNames',{'CaseID','AngleDeg','PathIndex','K3_kNm','OrderedRank','DiscreteCorrespondenceLabel','Factor','DominantMember','DominantClass',...
 'GlobalM2BendingFraction','DominantMemberFraction','LegFraction','BraceFraction','CrossbarFraction'});
O=cell2table(pathOverlap,'VariableNames',{'CaseID','AngleDeg','PreviousIndex','NextIndex','PreviousK3','NextK3','AdjacentFirstToFirstMAC',...
 'MatchedCriticalModeMAC','FirstTwoSubspaceMinimumCosineSquared','PreviousRelativeGap12','NextRelativeGap12','NearCluster','CriticalDiscreteLabel','AmbiguousIsolatedMatch'});
writetable(L,fullfile(out,'spectral_path_modes.csv'));writetable(O,fullfile(out,'spectral_path_correspondence.csv'));
for block=["D01" "D04"]
 for k2=cfg.CrossShapeGrid_kNm(:).'
  for k3=cfg.CrossShapeGrid_kNm(:).'
   a=T(T.CaseID==block+"_N05_T1" & T.K2_kNm==k2 & T.K3_kNm==k3,:);
   b=T(T.CaseID==block+"_N05_T4" & T.K2_kNm==k2 & T.K3_kNm==k3,:);
   shape(end+1,:)={char(block),5,cfg.CrossShapeDirectionDeg,k2,k3,a.ExactLowerFactor,b.ExactLowerFactor,a.ExactLowerFactor/b.ExactLowerFactor,...
    a.ExactDominantClass,b.ExactDominantClass,a.ExactGlobalM2Fraction,b.ExactGlobalM2Fraction};
  end
 end
end
S=cell2table(shape,'VariableNames',{'Block','PhysicalPanels','AngleDeg','K2_kNm','K3_kNm','X3Factor','LambdaFactor','X3ToLambdaFactorRatio',...
 'X3Class','LambdaClass','X3M2Fraction','LambdaM2Fraction'});writetable(S,fullfile(out,'cross_shape_comparison.csv'));
receipt=struct('Pass',true,'States',height(T),'ExactStates',nnz(T.HasExact),'SpectralOnlyStates',nnz(~T.HasExact),...
 'InteractionRectangles',height(I),'FixedForceComparisons',height(F),'MonotonicBracketComparisons',height(N),...
 'MonotonicSeparated',nnz(N.CertifiedNondecreasing),'MonotonicViolations',nnz(N.Violation),'MeshChecks',height(M),...
 'MaximumSelectedMeshRelativeDifference',max(abs(M.RelativeMeshDifference)),...
 'MaximumRitzToExactRelativeDifference',max(abs(T.RitzRelativeDifference),[],'omitnan'),...
 'MinimumRitzExactFirstModeMAC',min(T.FirstModeMAC,[],'omitnan'),...
 'MaximumAbsoluteOwnToFixedForceResponseDifference',max(abs(F.OwnRelativeToP0)),...
 'SpectralPathModeRows',height(L),'SpectralPathSteps',height(O),'NearClusterSteps',nnz(O.NearCluster),...
 'AmbiguousCriticalMatches',nnz(O.AmbiguousIsolatedMatch),'CrossShapePairs',height(S),...
 'Scope','Exploratory fixed-section LC3 parameter surfaces and discrete spectral correspondence.',...
 'UTC',char(datetime('now','TimeZone','UTC')));
computation_verify_inputs(stageRoot,inputRecords);receipt.InputFiles=inputRecords;receipt.SourceDirectory=source;receipt.OutputDirectory=out;
core_write_json(fullfile(out,'analysis_receipt.json'),receipt);disp(receipt);
end
function q=pick(T,k2,k3)
q=T(T.K2_kNm==k2 & T.K3_kNm==k3,:);assert(height(q)==1,'study:NonuniqueState','Exactly one requested state is required.');
end
