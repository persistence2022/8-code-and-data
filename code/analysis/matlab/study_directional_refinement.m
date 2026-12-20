function receipt=study_directional_refinement(stage,witnessRun)

if nargin<1,stage=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));end
stage=char(java.io.File(stage).getCanonicalPath());
addpath(fullfile(stage,'code','mass'));
if nargin<2||isempty(witnessRun),witnessRun=computation_archive(stage,'mass');end
addpath(fullfile(stage,'code','mass'));core_mass_init(stage);
protocol=jsondecode(fileread(fullfile(stage,'protocol','directional_refinement_current.json')));
stamp=char(datetime('now','TimeZone','UTC','Format','yyyyMMdd_HHmmss'));
out=fullfile(stage,'results','directional',['fresh_' stamp]);assert(~isfolder(out));mkdir(out);
files=[dir(fullfile(stage,'code','mass','*.m'));dir(fullfile(stage,'code','mechanics','*.m'))];
sources=struct('Path',{},'SHA256',{});
for j=1:numel(files),p=fullfile(files(j).folder,files(j).name);sources(end+1)=struct('Path',erase(p,[stage filesep]),'SHA256',core_file_hash(p));end
sources(end+1)=struct('Path',fullfile('code','analysis','matlab','study_directional_refinement.m'),'SHA256',core_file_hash(mfilename('fullpath')+".m"));
core_writejson(fullfile(out,'source_at_start.json'),sources);core_writejson(fullfile(out,'protocol_used.json'),protocol);
reference=readtable(fullfile(stage,'inputs','directional','box_mesh_factors.csv'));
inputRecords=computation_direction_inputs(stage,witnessRun);
rows={};freshH=0;tAll=tic;
for ti=1:2
 ts=[1 4];id=sprintf('D01_N06_T%d',ts(ti));
 cf=fullfile(witnessRun,id,'completed.json');c=jsondecode(fileread(cf));a=load(fullfile(stage,'inputs','mass',[id '.mat']));cfg=core_portable_config(a.caseData);
 for n=[4 8]
  o=beam_default_options();o.Segments=n;o.SecondOrder=false;o.ComputeFatigue=false;
  E=prepare_prepare_design(cfg,c.CommonIDs,o,struct('Mode','physical','K2_kNm',0,'K3_kNm',inf));E.CaseID=id;
  htime=tic;H=core_prestress_harmonics(E);hs=toc(htime);freshH=freshH+1;
  ref=reference.BoxStableLower(reference.Topology==ts(ti)&reference.Segments==4);
  if n==4,betas=protocol.RelativeFactorMultipliers(:).';else,betas=protocol.RelativeFactorMultipliers(1);end
  for beta=betas
   p=struct('AcceptanceFactor',beta*ref,'AngleSectorWidths_deg',protocol.AngleSectorWidths_deg(:).');t=tic;Q=core_continuous_stability(E,H,p);sec=toc(t);
   coverage=zeros(16,1);boundError=0;
   if Q.RootBoxPass,coverage(:)=360;else
    for lc=1:16
     T=Q.TrialTable(Q.TrialTable.LoadCase_0All==lc & Q.TrialTable.Pass,:);[~,ord]=sort(T.Left_deg);T=T(ord,:);
     if ~isempty(T)
      assert(all(T.Right_deg>T.Left_deg));assert(all(T.Left_deg(2:end)>=T.Right_deg(1:end-1)-1e-10));coverage(lc)=sum(T.Right_deg-T.Left_deg);
      for k=1:height(T)
       upper=core_sector_prestress_upper(H,lc,T.Left_deg(k),T.Right_deg(k));
       for f=[.1 .5 .9]
        angle=T.Left_deg(k)+f*(T.Right_deg(k)-T.Left_deg(k));actual=H.A_N(:,:,lc)+H.B_N(:,:,lc)*cosd(angle)+H.C_N(:,:,lc)*sind(angle);
        boundError=max(boundError,max((max(actual,[],2)-upper)./max(1,abs(upper))));
       end
      end
     end
    end
   end
   assert(boundError<1e-10);assert(logical(all(abs(coverage-360)<1e-9))==Q.Pass);
   name=sprintf('%s_n%d_beta%03d',id,n,round(100*beta));save(fullfile(out,[name '.mat']),'Q','H','p','coverage','boundError','hs','sec','-v7');writetable(Q.TrialTable,fullfile(out,[name '_trials.csv']));
   rows(end+1,:)={id,ts(ti),n,beta,p.AcceptanceFactor,Q.RootBoxPass,Q.Pass,Q.Trials,Q.UnresolvedLeafSectors,min(coverage),boundError,hs,sec,H.MaximumRelativeReconstructionError,core_file_hash(cf)};
   T=cell2table(rows,'VariableNames',{'CaseID','Topology','Segments','FactorRelativeToInheritedN4Box','AcceptanceFactor','RootBoxPass','AdaptivePass','Trials','UnresolvedLeaves','MinimumCoveredAngle_deg','SampledBoundViolationRelative','HarmonicSeconds','QualificationSeconds','HarmonicRelativeError','WitnessSHA256'});writetable(T,fullfile(out,'summary.csv'));
   fprintf('%s: root=%d adaptive=%d trials=%d time=%.3fs\n',name,Q.RootBoxPass,Q.Pass,Q.Trials,sec);
  end
 end
end
for j=1:numel(sources),assert(strcmp(sources(j).SHA256,core_file_hash(fullfile(stage,sources(j).Path))),'study:SourceChanged','Source changed during directional computation.');end
receipt=struct('ExecutionComplete',true,'MATLAB',version,'FreshHarmonicConstructions',freshH,'FreshQualificationCases',height(T),'ElapsedSeconds',toc(tAll),'SourceStable',true,'ProtocolSHA256',core_file_hash(fullfile(stage,'protocol','directional_refinement_current.json')),'RunRelative',erase(out,[stage filesep]),'Scope','Exploratory proportional-load refinement in the declared linear-elastic frozen-stress model; full16-row angular coverage checked per case. Previous evaluation geometries were not reused as untouched tests.');computation_verify_inputs(stage,inputRecords);receipt.InputFiles=inputRecords;receipt.WitnessRun=witnessRun;core_writejson(fullfile(out,'execution_receipt.json'),receipt);core_writejson(fullfile(stage,'results','directional','current_run.json'),receipt);disp(T);
end
