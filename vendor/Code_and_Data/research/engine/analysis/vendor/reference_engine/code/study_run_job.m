function row=study_run_job(caseRow,startType,budget,phase,sourceSignature)

P=study_paths();row=study_job_row('search',caseRow,startType,budget,phase);
out=fullfile(P.Results,phase,char(row.JobID));if ~isfolder(out),mkdir(out);end
cfg=study_case_config(caseRow,5);
jobSignature=study_sha256(jsonencode(struct('Schema','study_checks-job-2','Case',table2struct(caseRow), ...
    'Start',startType,'Budget',budget,'Source',sourceSignature,'Configuration',cfg),ConvertInfAndNaN=false));
finished=fullfile(out,'job_result.mat');coarseFile=fullfile(out,'coarse_result.mat');
if isfile(finished)
    A=load(finished,'jobSignature','row','Completion');
    assert(isfield(A,'Completion')&&A.Completion.Terminal&&A.row.Terminal, ...
        'study:IncompleteCache','Completed job has no valid terminal marker.');
    assert(strcmp(A.jobSignature,jobSignature),'study:CacheMismatch','Completed job scientific inputs changed.');
    row=A.row;return;
end
clock=tic;
if isfile(coarseFile)
    A=load(coarseFile,'jobSignature','R','CoarseComplete');
    assert(isfield(A,'CoarseComplete')&&A.CoarseComplete&&strcmp(A.jobSignature,jobSignature), ...
        'study:CoarseCacheMismatch','Coarse result is incomplete or has different inputs.');
    R=A.R;
else
    options=struct('BudgetCalls',budget,'StartType',char(startType), ...
        'CheckpointPath',fullfile(out,'search_checkpoint.mat'),'Resume',true,'EvaluationMode','screened');
    R=study_budget_search(cfg,options);
    study_atomic_save(coarseFile,struct('jobSignature',jobSignature,'cfg',cfg,'R',R,'CoarseComplete',true));
end
row.InvocationSearchSeconds=toc(clock);row.SearchSeconds=R.Budget.ElapsedWallSeconds;
row.SearchSolverSeconds=R.Budget.SolverElapsedSeconds;row.SearchCalls=R.Budget.UsedCalls;
row.SearchFailedCalls=R.Budget.FailedCalls;row.SearchInterruptedCalls=R.Budget.InterruptedCalls;
row.SearchCacheHits=R.Budget.CacheHits;row.Termination=string(R.TerminationReason);
row.HasCoarseFeasible=logical(R.HasFeasible);
fineEnvelope=[];F=struct('Status',"not-attempted",'Pending',false,'Calls',0, ...
    'InterruptedCalls',0,'Seconds',0,'Ratio',NaN,'Feasible',false,'FailureIdentifier',"",'FailureMessage',"");
fineStateFile=fullfile(out,'fine_state.mat');
if isfile(fineStateFile)
    A=load(fineStateFile,'jobSignature','F','fineEnvelope');
    assert(strcmp(A.jobSignature,jobSignature),'study:FineCacheMismatch','Fine state inputs changed.');
    F=A.F;fineEnvelope=A.fineEnvelope;
    if F.Pending
        F.InterruptedCalls=F.InterruptedCalls+1;F.Pending=false;F.Status="not-attempted";
        study_atomic_save(fineStateFile,struct('jobSignature',jobSignature,'F',F,'fineEnvelope',fineEnvelope));
    end
end
if R.HasFeasible
    row.Mass_kg=R.BestFeasible.Mass_kg;row.CoarseRatio=R.BestFeasible.Envelope.MaxConstraintRatio;
    if F.Status=="not-attempted"
        t=tic;
        try
            cfgFine=cfg;cfgFine.Analysis.AngleStepDeg=1;
            model=lt_build_model(cfgFine);sections=lt_section_library(cfgFine);
            sectionIDs=R.BestFeasible.SectionIDs;
            F.Pending=true;F.Calls=F.Calls+1;F.Status="running";
            study_atomic_save(fineStateFile,struct('jobSignature',jobSignature,'F',F,'fineEnvelope',fineEnvelope));
            fineEnvelope=lt_analyze_envelope(model,sections,sectionIDs,cfgFine,'full');
            F.Ratio=fineEnvelope.MaxConstraintRatio;F.Feasible=lt_envelope_feasible(fineEnvelope,cfgFine);
            if F.Feasible,F.Status="feasible";else,F.Status="infeasible";end
            F.Pending=false;F.Seconds=F.Seconds+toc(t);
        catch ME
            F.Pending=false;F.Status="analysis-failure";F.Seconds=F.Seconds+toc(t);
            F.FailureIdentifier=string(ME.identifier);F.FailureMessage=string(ME.message);
        end
        study_atomic_save(fineStateFile,struct('jobSignature',jobSignature,'F',F,'fineEnvelope',fineEnvelope));
    end
end
row.FineStatus=F.Status;row.FineRatio=F.Ratio;row.FineFeasible=F.Feasible;
row.FineCalls=F.Calls;row.FineInterruptedCalls=F.InterruptedCalls;row.FineSeconds=F.Seconds;
row.TotalEnvelopeCalls=row.SearchCalls+row.FineCalls;row.CostComplete=true;
if row.Termination=="analysis-error" || row.Termination=="growth-analysis-failure"
    row.JobStatus="search-analysis-failure";
    bad=R.Trace.FailureIdentifier~="";
    if any(bad),k=find(bad,1,'last');row.FailureIdentifier=string(R.Trace.FailureIdentifier(k));row.FailureMessage=string(R.Trace.FailureMessage(k));end
elseif F.Status=="analysis-failure"
    row.JobStatus="fine-analysis-failure";row.FailureIdentifier=F.FailureIdentifier;row.FailureMessage=F.FailureMessage;
elseif ~R.HasFeasible
    row.JobStatus="unresolved-no-feasible-observed";
elseif F.Feasible
    row.JobStatus="verified-feasible";
else
    row.JobStatus="fine-infeasible";
end
row.Terminal=true;
Completion=struct('Schema','study_checks-terminal-2','Terminal',true,'SourceSignature',sourceSignature);
study_atomic_save(finished,struct('jobSignature',jobSignature,'row',row,'cfg',cfg,'R',R,'fineEnvelope',fineEnvelope,'FineState',F,'Completion',Completion));
writetable(row,fullfile(out,'job_summary.csv'));
if ~isempty(fineEnvelope)
    writetable(fineEnvelope.MemberTable,fullfile(out,'fine_members.csv'));
    cfgFine=cfg;cfgFine.Analysis.AngleStepDeg=1;
    model=lt_build_model(cfgFine);sections=lt_section_library(cfgFine);sectionIDs=R.BestFeasible.SectionIDs;
    study_atomic_save(fullfile(out,'fine_design.mat'),struct('cfgFine',cfgFine,'model',model,'sections',sections,'sectionIDs',sectionIDs,'fineEnvelope',fineEnvelope));
end
end
