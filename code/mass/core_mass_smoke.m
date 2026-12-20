function receipt=core_mass_smoke(stageRoot)
stageRoot=core_mass_init(stageRoot);core_mass_prepare(stageRoot);p=jsondecode(fileread(fullfile(stageRoot,'protocol','mass_design_planned.json')));
base=fullfile(stageRoot,'results','mass_smoke');if ~isfolder(base),mkdir(base);end
out=tempname(base);mkdir(out);
diary(fullfile(out,'execution.log'));stopDiary=onCleanup(@()diary('off'));
reg=readtable(fullfile(stageRoot,'inputs','mass','geometry_registry.csv'),'TextType','string');reg=reg(reg.BlockID=="D01" & reg.X3TargetAngle_deg==45,:);rows={};timer=tic;
for j=1:height(reg)
 a=load(fullfile(stageRoot,'inputs','mass',reg.CaseID(j)+".mat"));d=a.caseData;cfg=core_portable_config(d);
 op=struct('BudgetCalls',p.SmokeBudgetCallsPerCase,'StartType',p.SmokeStart,'Resume',false,'CheckpointPath',fullfile(out,reg.CaseID(j)+"_checkpoint.mat"),'TraceCSVPath',fullfile(out,reg.CaseID(j)+"_trace.csv"),'Verbose',true);
 R=core_budget_search(cfg,op);save(fullfile(out,reg.CaseID(j)+"_search.mat"),'R','-v7.3');fineSec=NaN;fineMax=NaN;
 if R.HasFeasible
  cfg.Analysis.AngleStepDeg=p.FinalAngleStep_deg;t=tic;fine=lt_analyze_envelope(d.Model,d.Sections,R.BestFeasible.SectionIDs,cfg,'full');fineSec=toc(t);fineMax=fine.MaxConstraintRatio;save(fullfile(out,reg.CaseID(j)+"_fine.mat"),'fine','cfg','-v7.3');
 end
 rows(end+1,:)={char(reg.CaseID(j)),R.Budget.UsedCalls,R.HasFeasible,R.BestFeasibleMass_kg,R.Budget.ElapsedWallSeconds,R.Budget.SolverElapsedSeconds,fineSec,fineMax,char(R.TerminationReason)};
 writetable(cell2table(rows,'VariableNames',{'CaseID','Calls','HasFeasible','Mass_kg','WallSeconds','SolverSeconds','Final1degSeconds','FinalMaxRatio','Termination'}),fullfile(out,'smoke_summary.csv'));
end
pass=all(cell2mat(rows(:,3)))&&all(cell2mat(rows(:,8))<=1+1e-6);
receipt=struct('Pass',pass,'OutputRelative',erase(out,[stageRoot filesep]),'Environment',version,'ActualSeconds',toc(timer),'NewSearchCalls',sum(cell2mat(rows(:,2))),'DevelopmentOnly',true,'EvaluationOutcomesRead',false,'FinishedUTC',char(datetime('now','TimeZone','UTC')));
core_writejson(fullfile(out,'execution_receipt.json'),receipt);disp(receipt);
core_writejson(fullfile(base,'latest_run.json'),receipt);assert(pass,'study:SmokeAcceptance','A smoke candidate failed its declared envelope.');
end
