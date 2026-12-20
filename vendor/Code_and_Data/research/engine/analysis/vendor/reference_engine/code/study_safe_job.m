function row=study_safe_job(kind,C,startType,budget,phase,sourceSignature)

try
    if strcmp(kind,'search'),row=study_run_job(C,startType,budget,phase,sourceSignature);
    else,row=study_fixed_job(C,phase,sourceSignature);end
catch ME
    row=study_job_row(kind,C,startType,budget,phase);
    row.JobStatus="job-error";row.Terminal=true;
    row.FailureIdentifier=string(ME.identifier);row.FailureMessage=string(ME.message);
    P=study_paths();out=fullfile(P.Results,phase,char(row.JobID));

    try
        if ~isfolder(out),mkdir(out);end
        study_atomic_save(fullfile(out,'job_failure.mat'),struct('row',row,'sourceSignature',sourceSignature,'Exception',ME));
    catch persistenceError
        row.FailureMessage=row.FailureMessage+" | Failure-ledger persistence: "+string(persistenceError.message);
    end
end
end
