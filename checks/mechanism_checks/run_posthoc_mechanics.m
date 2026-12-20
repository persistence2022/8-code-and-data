function receipt=run_posthoc_mechanics(stageRoot,source,out)

addpath(fullfile(stageRoot,'code','mechanics'));core_setup_paths(stageRoot);
v=fullfile(stageRoot,'checks','mechanism_checks');
if nargin<2||isempty(source),source=computation_archive(stageRoot,'biaxial');end
if nargin<3||isempty(out),out=fullfile(stageRoot,'results','mechanics_diagnostics',char(java.util.UUID.randomUUID));end
if ~isfolder(out),mkdir(out);end
assert(~strcmp(source,computation_archive(stageRoot,'biaxial'))||~strcmp(source,out),'Reproduction:ArchivedOutput','Use a new output directory for archived inputs.');
inputRecords=computation_inputs(stageRoot,{source},false);
p=jsondecode(fileread(fullfile(v,'posthoc_validation_protocol.json')));context=study_mechanics_context(stageRoot);
dest=fullfile(out,'posthoc');if ~isfolder(dest),mkdir(dest);end
before=provenance();core_write_json(fullfile(dest,'context_before.json'),before);diary(fullfile(dest,'execution.log'));closeDiary=onCleanup(@()diary('off'));
timer=tic;T=readtable(fullfile(source,'states.csv'),'TextType','string');rows={};refinement={};cluster={};selected={};energies={};totalNew=0;

for j=1:height(T)
 if ~T.HasExact(j),continue;end
 b=loadBundle(T.Key(j));E=study_mechanics_prepare(stageRoot,T.CaseID(j),T.Segments(j),T.K2_kNm(j),T.K3_kNm(j));
 a=recover_spring_axis_energy(E,b.Spectrum,b.Exact.ReferencePrestress_N);
 m=b.Exact.MemberModeSummary;dom=b.Exact.DominantModeMember;classFraction=zeros(1,3);
 for c=1:3,classFraction(c)=sum(m.BendingEnergyFraction(m.MemberClass==c));end
 energies(end+1,:)={char(T.Key(j)),char(T.CaseID(j)),T.AngleDeg(j),T.Segments(j),T.K2_kNm(j),T.K3_kNm(j),char(T.ForceField(j)),...
  a.SpringM2Energy,a.SpringM3Energy,a.BendingEnergy,a.AxialEnergy,a.TorsionEnergy,a.TotalPositiveElasticEnergy,a.SignedGeometricCoefficient,...
  a.DirectLogSensitivityM2,a.DirectLogSensitivityM3,a.EnergyBalanceRelativeError,dom,b.Exact.DominantModeMemberClass,...
  b.Exact.DominantMemberBendingEnergyFraction,classFraction(1),classFraction(2),classFraction(3),...
  b.Exact.GlobalM2BendingFraction,m.MaterialBendingEnergyM2(dom)/m.MaterialBendingEnergy(dom)};
 if T.FirstModeMAC(j)<.999
  s=b.Spectrum;n=nnz((s.Factors-s.Factors(1))/s.Factors(1)<.01);[U,~]=qr(s.ModeSignatures(:,1:n),0);projection=norm(U.'*s.ExactFirstSignature)^2;
  cluster(end+1,:)={char(T.Key(j)),T.FirstModeMAC(j),T.RelativeSpectralGap12(j),n,projection};
 end
end
A=cell2table(energies,'VariableNames',{'Key','CaseID','AngleDeg','Segments','K2_kNm','K3_kNm','ForceField','SpringM2Energy','SpringM3Energy',...
 'BendingEnergy','AxialEnergy','TorsionEnergy','TotalPositiveElasticEnergy','SignedGeometricCoefficient','DirectLogSensitivityM2','DirectLogSensitivityM3',...
 'EnergyBalanceRelativeError','ExactDominantMember','ExactDominantClass','ExactDominantMemberBendingFraction','ExactLegFraction','ExactBraceFraction',...
 'ExactCrossbarFraction','ExactGlobalM2BendingFraction','ExactDominantMemberM2BendingFraction'});
writetable(A,fullfile(out,'state_energy_and_sensitivity.csv'));
C=cell2table(cluster,'VariableNames',{'Key','IndividualFirstModeMAC','RelativeGap12','ClusterDimension','ExactFirstVectorProjectionIntoRitzCluster'});
writetable(C,fullfile(out,'near_multiple_mode_diagnostics.csv'));

Q=T(T.HasExact & T.Segments==4 & abs(T.RitzRelativeDifference)>.001,:);
for j=1:height(Q)
 E=study_mechanics_prepare(stageRoot,Q.CaseID(j),8,Q.K2_kNm(j),Q.K3_kNm(j));P=[];
 if Q.ForceField(j)=="P0",ref=study_mechanics_prepare(stageRoot,Q.CaseID(j),8,0,inf);P=study_mechanics_reference(ref,3,Q.AngleDeg(j));end
 b=solve(E,Q.AngleDeg(j),P,char(Q.Key(j))+"_refined_n8",'mesh-diagnostic');r=b.Exact;s=b.Spectrum;
 refinement(end+1,:)={char(Q.Key(j)),Q.ExactLowerFactor(j),r.StableLowerFactor,(r.StableLowerFactor-Q.ExactLowerFactor(j))/Q.ExactLowerFactor(j),...
  Q.RitzRelativeDifference(j),(s.Factors(1)-r.StableLowerFactor)/r.StableLowerFactor,s.ExactFirstModeMACs(1)};
end
R=cell2table(refinement,'VariableNames',{'OriginalKey','N4ExactLower','N8ExactLower','ExactRelativeMeshDifference','N4RitzRelativeDifference','N8RitzRelativeDifference','N8FirstModeMAC'});
writetable(R,fullfile(out,'spectral_mesh_diagnostics.csv'));

delta=log(p.PerturbationFactor);
for j=1:numel(p.SelectedSecants)
 q=p.SelectedSecants(j);id=string(q.CaseID);angle=str2double(q.AngleDeg);axis=str2double(q.VaryingAxis);
 center=sqrt(str2double(q.LowStiffness_kNm)*str2double(q.HighStiffness_kNm));other=str2double(q.OtherAxisStiffness_kNm);
 if axis==2,k=[center other];else,k=[other center];end
 E=study_mechanics_prepare(stageRoot,id,4,k(1),k(2));b0=solve(E,angle,[],sprintf('sensitivity_%02d_center_own',j),'sensitivity');
 P=b0.Exact.ReferencePrestress_N;a=recover_spring_axis_energy(E,b0.Spectrum,P);plus=[];minus=[];fixedPlus=[];fixedMinus=[];
 for sign=[-1 1]
  ks=k;ks(axis-1)=ks(axis-1)*exp(sign*delta);F=study_mechanics_prepare(stageRoot,id,4,ks(1),ks(2));
  own=solve(F,angle,[],sprintf('sensitivity_%02d_sign%+d_own',j,sign),'sensitivity');fixed=solve(F,angle,P,sprintf('sensitivity_%02d_sign%+d_fixedCenter',j,sign),'sensitivity');
  if sign<0,minus=own;fixedMinus=fixed;else,plus=own;fixedPlus=fixed;end
 end
 hfDirect=[a.DirectLogSensitivityM2 a.DirectLogSensitivityM3];hfDirect=hfDirect(axis-1);
 dP=(plus.Exact.ReferencePrestress_N-minus.Exact.ReferencePrestress_N)/(2*delta);
 hfForce=-(dP.'*a.UnitSegmentGeometricEnergy)/a.SignedGeometricCoefficient;
 ownSec=log(plus.Spectrum.Factors(1)/minus.Spectrum.Factors(1))/(2*delta);
 fixedSec=log(fixedPlus.Spectrum.Factors(1)/fixedMinus.Spectrum.Factors(1))/(2*delta);
 ownLo=log(plus.Exact.StableLowerFactor/minus.Exact.UnstableUpperFactor)/(2*delta);
 ownHi=log(plus.Exact.UnstableUpperFactor/minus.Exact.StableLowerFactor)/(2*delta);
 fixedLo=log(fixedPlus.Exact.StableLowerFactor/fixedMinus.Exact.UnstableUpperFactor)/(2*delta);
 fixedHi=log(fixedPlus.Exact.UnstableUpperFactor/fixedMinus.Exact.StableLowerFactor)/(2*delta);
 rows(end+1,:)={j,char(id),angle,axis,k(1),k(2),delta,b0.Exact.StableLowerFactor,ownLo,ownHi,fixedLo,fixedHi,...
  ownSec,fixedSec,hfDirect,hfForce,hfDirect+hfForce,ownSec-hfDirect-hfForce,a.RelativeSpectralGap12,...
  a.DirectLogSensitivityM2,a.DirectLogSensitivityM3,b0.Spectrum.GlobalM2BendingFraction(1)};
 selected(end+1,:)={j,char(id),axis,str2double(q.LowStiffness_kNm),str2double(q.HighStiffness_kNm),other,str2double(q.SignedLogSecantSensitivity)};
 fprintf('SENSITIVITY %d exact own [%g,%g] fixed [%g,%g] HF %g + %g = %g\n',j,ownLo,ownHi,fixedLo,fixedHi,hfDirect,hfForce,hfDirect+hfForce);
end
H=cell2table(rows,'VariableNames',{'Selection','CaseID','AngleDeg','Axis','CenterK2','CenterK3','LogPerturbation','CenterExactLower',...
 'OwnExactSecantLower','OwnExactSecantUpper','FixedExactSecantLower','FixedExactSecantUpper','OwnRitzSecant','FixedRitzSecant',...
 'HFDirectSpringTerm','HFForceRedistributionTerm','HFPredictedOwnSensitivity','RitzSecantMinusHF','RelativeSpectralGap12',...
 'CenterDirectM2Sensitivity','CenterDirectM3Sensitivity','CenterMaterialM2BendingFraction'});
writetable(H,fullfile(out,'local_sensitivity_counterfactual.csv'));
computation_verify_inputs(stageRoot,inputRecords);after=provenance();assert(isequaln(before,after),'study:PosthocSourceDrift','Posthoc sources or input protocol changed during execution.');
core_write_json(fullfile(dest,'context_after.json'),after);
receipt=struct('Pass',true,'PosthocExploratory',true,'FreshExactAndSpectrumStates',totalNew,'EnergyRecoveredStates',height(A),...
 'SpectralMeshDiagnostics',height(R),'MaximumN8RitzRelativeDifference',max(abs(R.N8RitzRelativeDifference)),...
 'MaximumSelectedExactMeshRelativeDifference',max(abs(R.ExactRelativeMeshDifference)),...
 'NearMultipleModes',height(C),'MinimumExactFirstProjectionIntoCluster',min(C.ExactFirstVectorProjectionIntoRitzCluster),...
 'LocalSensitivitySelections',height(H),'AllOwnSecantIntervalsNegative',all(H.OwnExactSecantUpper<0),...
 'MaximumAbsoluteHFDifference',max(abs(H.RitzSecantMinusHF)),'MaximumEnergyBalanceError',max(A.EnergyBalanceRelativeError),...
 'SourceDirectory',source,'OutputDirectory',out,'InputFiles',inputRecords,'ElapsedSeconds',toc(timer),'Context',before,'UTC',char(datetime('now','TimeZone','UTC')));
core_write_json(fullfile(out,'posthoc_receipt.json'),receipt);disp(receipt);

 function b=loadBundle(key),z=load(fullfile(source,[char(key) '.mat']),'bundle');b=z.bundle;end
 function b=solve(E,angle,P,key,group)
  key=char(key);file=fullfile(dest,[key '.mat']);assert(~isfile(file),'study:PosthocOverwrite','Preserve prior results; choose a new diagnostic directory for reruns.');
  r=prepare_stability_from_E(E,3,angle,P);s=study_mechanics_spectrum(E,r.ReferencePrestress_N,6,r);
  b=struct('Key',key,'Group',group,'Exact',r,'Spectrum',s);bundle=b;save(file,'bundle','-v7.3');
  rec=struct('SourceContextSHA256',context.SHA256,'PosthocProtocolSHA256',study_mechanics_sha256(fullfile(v,'posthoc_validation_protocol.json'),true),...
   'Key',key,'MATSHA256',study_mechanics_sha256(file,true));core_write_json([file '.receipt.json'],rec);totalNew=totalNew+1;
 end
 function z=provenance()
  names={'run_posthoc_mechanics.m','recover_spring_axis_energy.m','posthoc_validation_protocol.json'};manifest=cell(numel(names),2);
  for k=1:numel(names),manifest(k,:)={names{k},study_mechanics_sha256(fullfile(v,names{k}),true)};end
  z=struct('FormalContextSHA256',study_mechanics_context(stageRoot).SHA256,'AdditionalManifest',{manifest});
 end
end
