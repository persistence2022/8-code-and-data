function receipt=core_qualification_smoke(stageRoot)
stageRoot=core_mass_init(stageRoot);pointer=jsondecode(fileread(fullfile(stageRoot,'results','mass_smoke','latest_run.json')));assert(pointer.Pass);
smoke=fullfile(stageRoot,pointer.OutputRelative);[~,tag]=fileparts(smoke);out=fullfile(stageRoot,'checks','mass_qualification',tag);if ~isfolder(out),mkdir(out);end
p=jsondecode(fileread(fullfile(stageRoot,'protocol','continuous_direction_stability_initial.json')));rows={};timer=tic;
for topo=[1 4]
 id=sprintf('D01_N06_T%d',topo);a=load(fullfile(stageRoot,'inputs','mass',[id '.mat']));d=a.caseData;
 b=load(fullfile(smoke,[id '_search.mat']));ids=b.R.BestFeasible.SectionIDs;
 native=load(fullfile(smoke,[id '_fine.mat']));cfg=core_portable_config(d);cfg.Analysis.AngleStepDeg=native.cfg.Analysis.AngleStepDeg;
 o=beam_default_options();o.Segments=1;o.SecondOrder=false;o.AngleStep=1;o.ComputeFatigue=true;
 E=prepare_prepare_design(cfg,ids,o,struct('Mode','physical','K2_kNm',0,'K3_kNm',inf));E.CaseID=id;
 t=tic;new=core_connection_envelope(E,'full');seconds=toc(t);
 diff=abs(new.MaxConstraintRatio-native.fine.MaxConstraintRatio);memberDiff=max(abs(new.MemberTable.MaxUtilization-native.fine.MemberTable.MaxUtilization));
 assert(diff<1e-8 && memberDiff<1e-7,'study:ConnectionKernelAnchor','Original connection differs from the retained kernel.');
 rows(end+1,:)={id,'original-connection',diff,memberDiff,seconds,new.MaxConstraintRatio};
 o.Segments=4;o.ComputeFatigue=false;F=prepare_prepare_design(cfg,ids,o,struct('Mode','physical','K2_kNm',0,'K3_kNm',inf));F.CaseID=id;
 H=core_prestress_harmonics(F);Q=core_continuous_stability(F,H,p);assert(Q.Pass,'study:SmokeBoxFailed','The development comparison box did not pass.');save(fullfile(out,[id '_harmonic_box.mat']),'H','Q','ids','cfg','-v7');writetable(Q.TrialTable,fullfile(out,[id '_box_trials.csv']));
 fprintf('%s kernel error%.3g harmonic error%.3g boxpass%d trials%d\n',id,diff,H.MaximumRelativeReconstructionError,Q.Pass,Q.Trials);
 if topo==1
  E=prepare_prepare_design(cfg,ids,setfield(o,'Segments',1),struct('Mode','physical','K2_kNm',2500,'K3_kNm',2500));
  E.CaseID=id;t=tic;new=core_connection_envelope(E,'full');seconds=toc(t);rows(end+1,:)={id,'finite-biaxial',NaN,NaN,seconds,new.MaxConstraintRatio};
  save(fullfile(out,[id '_finite_envelope.mat']),'new','-v7.3');
 end
end
T=cell2table(rows,'VariableNames',{'CaseID','Scenario','OverallRatioDifference','MemberUtilizationMaxDifference','Seconds','MaxConstraintRatio'});writetable(T,fullfile(out,'connection_kernel_checks.csv'));
receipt=struct('Pass',true,'MATLAB',version,'ElapsedSeconds',toc(timer),'Cases',2,'NativeAnchorRows',2,'FiniteScenarioRows',1,'Scope','Development-only API and numerical sufficient-box smoke; no evaluation block outcomes used.');core_writejson(fullfile(out,'qualification_smoke_receipt.json'),receipt);disp(T);
end
