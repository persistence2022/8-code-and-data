function receipt=study_directional_followup(stage,witnessRun)
if nargin<1,stage=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));end
stage=char(java.io.File(stage).getCanonicalPath());
addpath(fullfile(stage,'code','mass'));
if nargin<2||isempty(witnessRun),witnessRun=computation_archive(stage,'mass');end
addpath(fullfile(stage,'code','mass'));core_mass_init(stage);
protocol=jsondecode(fileread(fullfile(stage,'protocol','directional_followup_current.json')));
out=fullfile(stage,'results','directional',['followup_' char(datetime('now','TimeZone','UTC','Format','yyyyMMdd_HHmmss'))]);assert(~isfolder(out));mkdir(out);
core_writejson(fullfile(out,'protocol_used.json'),protocol);
files=[dir(fullfile(stage,'code','mass','*.m'));dir(fullfile(stage,'code','mechanics','*.m'))];sources=struct('Path',{},'SHA256',{});
for j=1:numel(files),p=fullfile(files(j).folder,files(j).name);sources(end+1)=struct('Path',erase(p,[stage filesep]),'SHA256',core_file_hash(p));end
sources(end+1)=struct('Path',fullfile('code','analysis','matlab','study_directional_followup.m'),'SHA256',core_file_hash([mfilename('fullpath') '.m']));core_writejson(fullfile(out,'source_at_start.json'),sources);
inputRecords=computation_direction_inputs(stage,witnessRun);
rows={};modes={};tAll=tic;ks=[0 2500 25000];
for ti=1:2
 ts=[1 4];id=sprintf('D01_N06_T%d',ts(ti));cf=fullfile(witnessRun,id,'completed.json');c=jsondecode(fileread(cf));a=load(fullfile(stage,'inputs','mass',[id '.mat']));cfg=core_portable_config(a.caseData);
 for k2=ks
  if k2==0,k3=inf;else,k3=k2;end
  o=beam_default_options();o.Segments=4;o.SecondOrder=false;o.ComputeFatigue=false;
  E=prepare_prepare_design(cfg,c.CommonIDs,o,struct('Mode','physical','K2_kNm',k2,'K3_kNm',k3));E.CaseID=id;
  t=tic;H=core_prestress_harmonics(E);P=core_sector_prestress_upper(H,1:16,0,360);r=prepare_stability_from_E(E,3,0,P);baselineSec=toc(t);
  name=sprintf('%s_k%d',id,k2);save(fullfile(out,[name '_comparison_mode.mat']),'r','H','P','baselineSec','-v7');writetable(r.MemberModeSummary,fullfile(out,[name '_member_energy.csv']));writetable(r.ModeShapeSamples,fullfile(out,[name '_mode_samples.csv']));
  e=r.DominantModeMember;ix=find(E.Parent==e);actual=H.A_N(ix,:,:)+hypot(H.B_N(ix,:,:),H.C_N(ix,:,:));[peak,loc]=max(actual,[],'all','linear');[sub,en,lc]=ind2sub(size(actual),loc);phase=mod(atan2d(H.C_N(ix(sub),en,lc),H.B_N(ix(sub),en,lc)),360);
  fraction=sort(r.MemberModeSummary.BendingEnergyFraction,'descend');modes(end+1,:)={id,ts(ti),k2,k3,r.StableLowerFactor,r.UnstableUpperFactor,e,r.DominantMemberBendingEnergyFraction,sum(fraction(1:min(5,numel(fraction)))),r.GlobalM2BendingFraction,lc,phase,peak,baselineSec};
  for bi=1:numel(protocol.RelativeFactorMultipliers)
   beta=protocol.RelativeFactorMultipliers(bi);p=struct('AcceptanceFactor',beta*r.StableLowerFactor,'AngleSectorWidths_deg',protocol.AngleSectorWidths_deg(:).');t=tic;Q=core_continuous_stability(E,H,p);sec=toc(t);
   coverage=zeros(16,1);boundError=0;
   if Q.RootBoxPass,coverage(:)=360;else
    for l=1:16
     A=Q.TrialTable(Q.TrialTable.LoadCase_0All==l & Q.TrialTable.Pass,:);[~,ord]=sort(A.Left_deg);A=A(ord,:);
     if ~isempty(A)
      assert(all(A.Left_deg(2:end)>=A.Right_deg(1:end-1)-1e-10));coverage(l)=sum(A.Right_deg-A.Left_deg);
      for v=1:height(A)
       upper=core_sector_prestress_upper(H,l,A.Left_deg(v),A.Right_deg(v));
       for f=[.1 .5 .9]
        angle=A.Left_deg(v)+f*(A.Right_deg(v)-A.Left_deg(v));actual=H.A_N(:,:,l)+H.B_N(:,:,l)*cosd(angle)+H.C_N(:,:,l)*sind(angle);boundError=max(boundError,max((max(actual,[],2)-upper)./max(1,abs(upper))));
       end
      end
     end
    end
   end
   assert(boundError<1e-10);assert(logical(all(abs(coverage-360)<1e-9))==Q.Pass);
   tag=sprintf('%s_beta%07d',name,round(beta*1e6));save(fullfile(out,[tag '.mat']),'Q','p','coverage','boundError','sec','-v7');writetable(Q.TrialTable,fullfile(out,[tag '_trials.csv']));
   rows(end+1,:)={id,ts(ti),k2,k3,beta,p.AcceptanceFactor,Q.RootBoxPass,Q.Pass,Q.Trials,Q.UnresolvedLeafSectors,min(coverage),boundError,sec};
   T=cell2table(rows,'VariableNames',{'CaseID','Topology','K2_kNm_rad','K3_kNm_rad','FactorRelativeToFreshN4Box','AcceptanceFactor','RootBoxPass','AdaptivePass','Trials','UnresolvedLeaves','MinimumCoveredAngle_deg','SampledBoundViolationRelative','QualificationSeconds'});writetable(T,fullfile(out,'summary.csv'));
   fprintf('%s: root=%d adaptive=%d trials=%d time=%.3fs\n',tag,Q.RootBoxPass,Q.Pass,Q.Trials,sec);
  end
  U=cell2table(modes,'VariableNames',{'CaseID','Topology','K2_kNm_rad','K3_kNm_rad','BoxLowerFactor','BoxUpperFactor','DominantMember','Top1BendingFraction','Top5BendingFraction','M2BendingFraction','DominantCompressionLoadRow','DominantCompressionPeakAngle_deg','PeakCompression_N','BaselineSeconds'});writetable(U,fullfile(out,'comparison_modes.csv'));
 end
end
for j=1:numel(sources),assert(strcmp(sources(j).SHA256,core_file_hash(fullfile(stage,sources(j).Path))),'study:SourceChanged','Source changed during computation.');end
receipt=struct('ExecutionComplete',true,'MATLAB',version,'FreshComparisonModes',height(U),'FreshQualificationCases',height(T),'ElapsedSeconds',toc(tAll),'SourceStable',true,'ProtocolSHA256',core_file_hash(fullfile(stage,'protocol','directional_followup_current.json')),'RunRelative',erase(out,[stage filesep]),'Scope','Exploratory original/isotropic restraint comparison; n4 comparison modes and all16-row continuous direction qualifications.');computation_verify_inputs(stage,inputRecords);receipt.InputFiles=inputRecords;receipt.WitnessRun=witnessRun;core_writejson(fullfile(out,'execution_receipt.json'),receipt);core_writejson(fullfile(stage,'results','directional','current_run.json'),receipt);disp(T);
end
