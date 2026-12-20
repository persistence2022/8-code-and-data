function receipt=refine_fatigue_sampling(stageRoot)
addpath(fullfile(stageRoot,'code','mass'));core_mass_init(stageRoot);v=fullfile(stageRoot,'checks','numerical_checks');p=jsondecode(fileread(fullfile(v,'fatigue_sampling_protocol.json')));
out=fullfile(stageRoot,'results','mass_sampling','fatigue_sampling');if ~isfolder(out),mkdir(out);end
assert(~isfile(fullfile(out,'sampling_receipt.json')),'study:SamplingAlreadyComplete','Preserve completed scientific results; use an explicit new version.');
diary(fullfile(out,'execution.log'));guard=onCleanup(@()diary('off'));
ptr=jsondecode(fileread(fullfile(stageRoot,'results','mass','current_run.json')));run=fullfile(stageRoot,'results','mass',['formal_' ptr.Context(1:16)]);
cases={'D01_N06_T1','D01_N06_T4'};connections=[0 Inf;2500 2500];grids=[15 4;7.5 4;15 8;7.5 8];names={'inherited','fibre-refined','station-refined','joint-refined'};rows={};changes=0;
for ci=1:2
 id=cases{ci};a=load(fullfile(stageRoot,'inputs','mass',[id '.mat']));b=load(fullfile(run,id,'completed.mat'),'C');baseCfg=core_portable_config(a.caseData);
 if ci==1
  L=baseCfg.Load.Matrix;[U,~,group]=unique(L,'rows','stable');duplicates=table((1:size(L,1))',group,L(:,1),L(:,2),L(:,3),L(:,4),L(:,5),'VariableNames',{'RecordedRow','DistinctVectorID','Mxy_Nmm','Mz_Nmm','Fxy_N','Fz_N','GammaG'});
  duplicates.SourceFunction=repmat("vendor/Code_and_Data/research/engine/analysis/vendor/reference_engine/vendor/LatticeTowerMechanics/src/lt_load_matrix.m",height(duplicates),1);
  duplicates.SourceSHA256=repmat(string(core_file_hash(which('lt_load_matrix'))),height(duplicates),1);writetable(duplicates,fullfile(v,'duplicates.csv'));distinct=size(U,1);assert(distinct==14);
 end
 for cc=1:2
  baseline=[];baseGlobal=NaN;basePass=false;
  for gg=1:4
   cfg=baseCfg;cfg.Analysis.AngleStepDeg=.5;cfg.Fatigue.FibreAngles_deg=0:grids(gg,1):(360-grids(gg,1));cfg.Fatigue.SpatialFractions=linspace(0,1,grids(gg,2)+1);
   o=beam_default_options();o.Segments=1;o.SecondOrder=false;o.AngleStep=.5;o.ComputeFatigue=true;conn=struct('Mode','physical','K2_kNm',connections(cc,1),'K3_kNm',connections(cc,2));
   E=prepare_prepare_design(cfg,b.C.NominalIDs,o,conn);E.CaseID=id;t=tic;z=study_connection_envelope(E,'full');elapsed=toc(t);ids=b.C.NominalIDs;
   now=z.Fatigue.MemberTotalDamage;pass=z.MaxConstraintRatio<=1+1e-6;
   if gg==1,baseline=now;baseGlobal=z.MaxFatigueDamage;basePass=pass;end
   monotonic=all(now>=baseline-1e-10*max(1,abs(baseline)));assert(monotonic,'study:NestedFatigueGrid','Nested material-point grids decreased damage.');
   increase=max(now-baseline);relative=(z.MaxFatigueDamage-baseGlobal)/max(realmin,baseGlobal);critical=z.Fatigue.CriticalElement;
   crossed=pass~=basePass;changes=changes+crossed;
   rows(end+1,:)={id,connections(cc,1),connections(cc,2),names{gg},numel(cfg.Fatigue.FibreAngles_deg),numel(cfg.Fatigue.SpatialFractions),z.MaxFatigueDamage,increase,relative,z.MaxConstraintRatio,pass,crossed,critical,z.Fatigue.MemberCriticalFibreAngle_deg(critical),z.Fatigue.MemberCriticalStationFraction(critical),z.Fatigue.CriticalAngleDeg,elapsed};
   z=core_compact_envelope(z);z.Storage.Reconstruction='study_connection_envelope with the saved cfg and identical section IDs; all material-point choices retained.';
   save(fullfile(out,sprintf('%s_connection%d_%s.mat',id,cc,names{gg})),'z','ids','cfg','conn','-v7.3');
   fprintf('%s conn%d %s damage %.12g delta %.6g%% ratio %.12g accept%d crossed%d\n',id,cc,names{gg},z.MaxFatigueDamage,relative*100,z.MaxConstraintRatio,pass,crossed);
   T=cell2table(rows,'VariableNames',{'CaseID','K2_kNm','K3_kNm','MaterialPointGrid','Fibres','Stations','MaximumFatigueDamage','MaximumMemberAbsoluteIncrease','RelativeGlobalIncrease','MaxConstraintRatio','EnvelopeAccepted','AcceptanceChanged','CriticalMember','CriticalFibre_deg','CriticalStationFraction','CriticalLoadAngle_deg','ElapsedSeconds'});writetable(T,fullfile(out,'sampling_results.csv'));clear E z;
  end
 end
end
receipt=struct('Pass',true,'FreshEnvelopes',height(T),'InheritedGeometryCases',2,'GeometryConnectionStates',4,'AcceptanceChanges',changes,'MaximumRelativeGlobalIncrease',max(T.RelativeGlobalIncrease),'MaximumMemberAbsoluteIncrease',max(T.MaximumMemberAbsoluteIncrease),'RecordedLoadRows',16,'DistinctLoadVectors',distinct,'MATLAB',version,'ProtocolSHA256',core_file_hash(fullfile(v,'fatigue_sampling_protocol.json')),'ResultCacheUsed',false,'Scope',p.Scope,'FinishedUTC',char(datetime('now','TimeZone','UTC')));
core_writejson(fullfile(out,'sampling_receipt.json'),receipt);disp(receipt);
end
