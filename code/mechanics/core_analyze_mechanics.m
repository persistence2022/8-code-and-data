function receipt=core_analyze_mechanics(stageRoot,source,out)
if nargin<3,out=source;end
if ~isfolder(out),mkdir(out);end
files=dir(fullfile(source,'*.mat')); paths=arrayfun(@(x)fullfile(x.folder,x.name),files,'UniformOutput',false);
paths=[paths(:).',{fullfile(source,'states.csv')}];
paths{end+1}=fullfile(source,'angular_selection.csv');
inputRecords=computation_inputs(stageRoot,paths,false);
core_setup_paths(stageRoot);T=readtable(fullfile(source,'states.csv'),TextType='string');F=T(T.Purpose=="formal",:);cases=unique(F.CaseID);scenarios=unique(F(:,{'K2_kNm','K3_kNm'}),'rows');summary={};
for id=cases.'
 for j=1:height(scenarios)
  k2=scenarios.K2_kNm(j);k3=scenarios.K3_kNm(j);
  for tag=["own" "P0" "PInf"]
   U=select(id,k2,k3,tag);if isempty(U),continue;end
   [lo,n]=min(U.CriticalUpper);r=U(n,:);
   summary(end+1,:)={char(id),k2,k3,char(tag),height(U),lo,max(U.CriticalUpper),r.AngleDeg,r.DominantMember,r.DominantClass,...
    r.LegBendingFraction,r.BraceBendingFraction,r.CrossbarBendingFraction,r.GlobalM2BendingFraction,r.DominantMemberM2Fraction,...
    r.SpringToMaterialBendingEnergyRatio,max(U.AppliedToOwnPrestressRelativeDifference),r.ReferenceMass_kg};
  end
 end
end
S=cell2table(summary,'VariableNames',{'CaseID','K2_kNm','K3_kNm','FieldTag','DirectionCount','MinimumCriticalUpper','MaximumCriticalUpper',...
 'ControllingAngleDeg','DominantMember','DominantClass','LegBendingFraction','BraceBendingFraction','CrossbarBendingFraction',...
 'GlobalM2BendingFraction','DominantMemberM2Fraction','SpringToMaterialBendingEnergyRatio','MaximumAppliedToOwnPrestressDifference','ReferenceMass_kg'});
S.CaseID=string(S.CaseID);S.FieldTag=string(S.FieldTag);writetable(S,fullfile(out,'directional_summary.csv'));
ratio={};for j=1:height(scenarios)
 for tag=["own" "P0" "PInf"]
  U=S(S.K2_kNm==scenarios.K2_kNm(j)&S.K3_kNm==scenarios.K3_kNm(j)&S.FieldTag==tag,:);if height(U)~=2,continue;end
  x=U(U.CaseID=="C005_T1",:);l=U(U.CaseID=="C005_T4",:);
  ratio(end+1,:)={scenarios.K2_kNm(j),scenarios.K3_kNm(j),char(tag),x.MinimumCriticalUpper,l.MinimumCriticalUpper,x.MinimumCriticalUpper/l.MinimumCriticalUpper,x.ControllingAngleDeg,l.ControllingAngleDeg};
 end
end
Q=cell2table(ratio,'VariableNames',{'K2_kNm','K3_kNm','FieldTag','X3Minimum','LambdaMinimum','X3OverLambda','X3Angle','LambdaAngle'});writetable(Q,fullfile(out,'paired_threshold_order.csv'));
mono={};
for id=cases.'
 for angle=unique(F.AngleDeg).'
  U=F(F.CaseID==id&F.AngleDeg==angle&isinf(F.K3_kNm)&F.FieldTag=="P0",:);z=F(F.CaseID==id&F.AngleDeg==angle&F.K2_kNm==0&isinf(F.K3_kNm)&F.FieldTag=="own",:);U=sortrows([U;z],'K2_kNm');
  gap=U.CriticalLower(2:end)-U.CriticalUpper(1:end-1);mono(end+1,:)={char(id),angle,'M2',inf,min(gap),all(gap>=0)};
  for k2=[2500 inf]
   U=sortrows(F(F.CaseID==id&F.AngleDeg==angle&F.K2_kNm==k2&F.FieldTag=="P0",:),'K3_kNm');
   gap=U.CriticalLower(2:end)-U.CriticalUpper(1:end-1);mono(end+1,:)={char(id),angle,'M3',k2,min(gap),all(gap>=0)};
  end
 end
end
N=cell2table(mono,'VariableNames',{'CaseID','AngleDeg','VariedSpring','OtherSpring_kNm','MinimumSuccessiveBracketGap','Pass'});writetable(N,fullfile(out,'fixed_force_monotonicity.csv'));assert(all(N.Pass));
mesh={};for j=find(T.Segments==8).'
 a=T(j,:);ix=T.CaseID==a.CaseID&T.AngleDeg==a.AngleDeg&T.Segments==4&T.K2_kNm==a.K2_kNm&T.K3_kNm==a.K3_kNm&T.FieldTag==a.FieldTag;U=T(ix,:);assert(height(U)==1);
 mesh(end+1,:)={char(a.CaseID),a.AngleDeg,a.K2_kNm,a.K3_kNm,char(a.FieldTag),U.CriticalUpper,a.CriticalUpper,abs(U.CriticalUpper-a.CriticalUpper)/a.CriticalUpper};
end
V=cell2table(mesh,'VariableNames',{'CaseID','AngleDeg','K2_kNm','K3_kNm','FieldTag','n4Threshold','n8Threshold','RelativeDifference'});writetable(V,fullfile(out,'mesh_checks.csv'));
A=readtable(fullfile(source,'angular_selection.csv'),TextType='string');angular={};
for j=1:height(A)
 a=A(j,:);coarse=F(F.CaseID==a.CaseID&F.K2_kNm==a.K2_kNm&F.K3_kNm==a.K3_kNm&F.FieldTag=="own",:);[v,~]=min(coarse.CriticalUpper);
 allDirections=T(T.CaseID==a.CaseID&T.Segments==4&T.K2_kNm==a.K2_kNm&T.K3_kNm==a.K3_kNm&T.FieldTag=="own",:);[vn,k]=min(allDirections.CriticalUpper);angle=allDirections.AngleDeg(k);delta=mod(angle-a.CoarseMinimumAngleDeg+180,360)-180;
 angular(end+1,:)={char(a.CaseID),a.K2_kNm,a.K3_kNm,a.CoarseMinimumAngleDeg,v,angle,vn,(v-vn)/vn,abs(delta)==20,height(allDirections)};
end
G=cell2table(angular,'VariableNames',{'CaseID','K2_kNm','K3_kNm','CoarseMinimumAngleDeg','CoarseThreshold','RefinedMinimumAngleDeg','RefinedThreshold','RelativeCoarseOverestimate','RefinedMinimumAtBoundary','TotalSampledDirections'});writetable(G,fullfile(out,'angular_refinement.csv'));

tracking={};for id=cases.'
 for angle=[0 30]
  U=sortrows(F(F.CaseID==id&F.AngleDeg==angle&isinf(F.K3_kNm)&F.FieldTag=="own",:),'K2_kNm');
  for j=2:height(U)
   aa=load(fullfile(source,[char(U.StateKey(j-1)) '.mat']),'r');bb=load(fullfile(source,[char(U.StateKey(j)) '.mat']),'r');x=bb.r.NormalizedNodalMode(:,1:3);x=x(:);B=aa.r.NormalizedNodalModeBasis(:,1:3,:);B=reshape(B,[],size(B,3));v=aa.r.NormalizedNodalMode(:,1:3);v=v(:);
   mac1=abs(x'*v)^2/((x'*x)*(v'*v));macs=abs(B'*x).^2./(sum(B.^2,1).'*(x'*x));[best,idx]=max(macs);
   tracking(end+1,:)={char(id),angle,U.K2_kNm(j-1),U.K2_kNm(j),mac1,best,idx,U.DominantMember(j),U.DominantMemberM2Fraction(j)};
  end
 end
end
H=cell2table(tracking,'VariableNames',{'CaseID','AngleDeg','PreviousK2','CurrentK2','FirstModeNodalMAC','BestMACWithPreviousSixModes','BestPreviousModeIndex','CurrentDominantMember','CurrentDominantMemberM2Fraction'});writetable(H,fullfile(out,'descriptive_mode_correspondence.csv'));
massInvariant=true;for id=cases.',massInvariant=massInvariant&&max(T.ReferenceMass_kg(T.CaseID==id))==min(T.ReferenceMass_kg(T.CaseID==id));end
receipt=struct('Pass',all(N.Pass)&&massInvariant&&height(F)==552,'States',height(T),'FormalStates',height(F),'FixedForceMonotonicityPaths',height(N),...
 'MaxMeshRelativeDifference',max(V.RelativeDifference),'MaxLocalAngularCoarseOverestimate',max(G.RelativeCoarseOverestimate),...
 'AngularBoundaryCases',sum(G.RefinedMinimumAtBoundary),'AllUpperFailuresNonpositiveEnergy',all(T.FailureAtUpper=="nonpositive-assembled-energy"),...
 'MassInvariant',massInvariant,'MaximumZeroLoadCondensationError',max(T.ZeroLoadCondensationError),'MaximumStaticResidual',max(T.StaticResidual),...
 'MaximumScaledEigenResidual',max(T.ScaledEigenResidual),'Scope','Fixed-section C005 parameter scenarios under LC3 with prescribed rotational spring stiffnesses.',...
 'ModeCaveat','Six-mode correspondence is evaluated at the near-threshold factor of each state. Branch interpretation combines modal overlap, spectral separation and energy distributions.',...
 'FinishedUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')));
computation_verify_inputs(stageRoot,inputRecords);receipt.InputFiles=inputRecords;receipt.SourceDirectory=source;receipt.OutputDirectory=out;
core_write_json(fullfile(out,'analysis_receipt.json'),receipt);disp(receipt);disp(Q);
core_mechanics_figures(stageRoot,out,S,Q,G);
 function U=select(id,k2,k3,tag)
  use=tag;if tag=="P0"&&k2==0&&isinf(k3),use="own";end
  if tag=="PInf"&&isinf(k2)&&isinf(k3),use="own";end
  U=F(F.CaseID==id&F.K2_kNm==k2&F.K3_kNm==k3&F.FieldTag==use,:);
 end
end
