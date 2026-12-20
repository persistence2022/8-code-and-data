function summary=study_run_batch(kind,caseFile,phase,budget,workers,topologies)

P=study_paths();
validateattributes(workers,{'numeric'},{'scalar','integer','positive','finite'});
if strcmp(kind,'search'),validateattributes(budget,{'numeric'},{'scalar','integer','positive','finite'});end
C=readtable(caseFile,TextType='string');C=C(ismember(C.Topology,topologies),:);
assert(~isempty(C)&&numel(unique(C.CaseID))==height(C),'study:CasePlan','CaseID must be nonempty and unique.');
assert(all(strlength(C.CaseID)>0)&&all(strlength(C.FamilyID)>0),'study:CasePlan','Case and family labels must be present.');
[sig,src]=study_source_signature();out=fullfile(P.Results,phase);if ~isfolder(out),mkdir(out);end
if strcmp(kind,'search'),starts=["commonRoleSmall","commonRoleMid","commonRoleLarge"];else,starts="";end
Plan=struct('Schema','study_checks-batch-2','Kind',kind,'Cases',C,'InputSHA256',study_sha256(caseFile,true), ...
    'SourceSignature',sig,'Starts',starts,'BudgetCalls',budget,'Workers',workers,'Topologies',topologies);
PlanSignature=study_sha256(jsonencode(Plan,ConvertInfAndNaN=false));planFile=fullfile(out,'phase_plan.mat');
if isfile(planFile)
    A=load(planFile,'PlanSignature');assert(strcmp(A.PlanSignature,PlanSignature),'study:PhaseContextMismatch', ...
        'Phase inputs/source/budget changed. Use a new versioned phase; previous provenance was not overwritten.');
else
    study_atomic_save(planFile,struct('Plan',Plan,'PlanSignature',PlanSignature));
end
writetable(C,fullfile(out,'input_cases.csv'));writetable(src,fullfile(out,'model_source_manifest.csv'));
n=height(C)*numel(starts);rows=cell(n,1);caseIndex=zeros(n,1);startIndex=caseIndex;k=0;
for i=1:height(C)
    for j=1:numel(starts)
        k=k+1;caseIndex(k)=i;startIndex(k)=j;
        rows{k}=study_job_row(kind,C(i,:),starts(j),budget,phase);
    end
end
summary=vertcat(rows{:});summaryFile=fullfile(out,[kind '_summary.csv']);writetable(summary,summaryFile);
f=cell(n,1);registry=study_future_registry();cleanup=onCleanup(@()registry.cancelAndWait());
pool=[];
try
    pool=gcp('nocreate');if isempty(pool),pool=parpool('Processes',workers);end
    assert(pool.NumWorkers==workers,'study:WorkerCount','Active pool differs from planned worker count.');
    assert(~isa(pool,'parallel.ThreadPool'),'study:PoolType','This batch requires isolated process workers.');
catch ME
    for i=1:n,rows{i}=failureRow(rows{i},ME,"infrastructure-failure");end
end
if ~isempty(pool) && ~rows{1}.Terminal
    for i=1:n
        try
            f{i}=parfeval(pool,@study_safe_job,1,kind,C(caseIndex(i),:),starts(startIndex(i)),budget,phase,sig);registry.Futures=f;
        catch ME
            rows{i}=failureRow(rows{i},ME,"dispatch-failure");
        end
    end
    for i=1:n
        if ~isempty(f{i})
            try
                wait(f{i});rows{i}=fetchOutputs(f{i});
                assert(height(rows{i})==1&&rows{i}.Terminal,'study:NonTerminalWorker','Worker returned no single terminal row.');
            catch ME
                rows{i}=failureRow(study_job_row(kind,C(caseIndex(i),:),starts(startIndex(i)),budget,phase),ME,"infrastructure-failure");
            end
        end
        summary=vertcat(rows{:});writetable(summary,summaryFile);
        fprintf('%s: %d/%d collected; %s: %s\n',phase,i,n,rows{i}.JobID,rows{i}.JobStatus);
    end
end
summary=sortrows(vertcat(rows{:}),'JobID');
assert(height(summary)==n&&all(summary.Terminal),'study:IncompleteBatch','A planned job has no terminal ledger row.');
[finalSig,~]=study_source_signature();SourceStable=strcmp(sig,finalSig);
failed=contains(summary.JobStatus,"failure")|contains(summary.JobStatus,"error");
failures=summary(failed,:);writetable(summary,summaryFile);writetable(failures,fullfile(out,'failure_ledger.csv'));
Completion=struct('AllJobsTerminal',true,'PlannedJobs',n,'FailedJobs',sum(failed), ...
    'SourceStable',SourceStable,'AllComputationsSucceeded',~any(failed)&&SourceStable, ...
    'Meaning','Terminal accounting records case completion. Feasibility and convergence are evaluated separately.');
study_atomic_save(fullfile(out,'phase_complete.mat'),struct('summary',summary,'Completion',Completion,'PlanSignature',PlanSignature,'sig',sig,'budget',budget,'workers',workers));
if ~Completion.AllComputationsSucceeded
    study_atomic_save(fullfile(out,'phase_failure.mat'),struct('failures',failures,'Completion',Completion));
    warning('study:BatchAttention','All jobs collected; %d failed. Source stable: %d. See failure_ledger.csv.',sum(failed),SourceStable);
end
end
function row=failureRow(row,ME,status)
row.JobStatus=status;row.Terminal=true;row.FailureIdentifier=string(ME.identifier);row.FailureMessage=string(ME.message);
end

