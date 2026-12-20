function row=study_job_row(kind,C,startType,budget,phase)

if strcmp(kind,'search'),jobID=C.CaseID+"_"+string(startType);else,jobID=C.CaseID;end
row=table(string(jobID),C.CaseID,C.FamilyID,C.Split,C.Topology,C.Edge,C.Nseg,C.Db_mm,C.Eta, ...
    "pending",false,"","",string(fullfile('results',phase,char(jobID))), ...
    'VariableNames',{'JobID','CaseID','FamilyID','Split','Topology','Edge','Nseg','Db_mm','Eta', ...
    'JobStatus','Terminal','FailureIdentifier','FailureMessage','ResultDirectory'});
if strcmp(kind,'search')
    row.StartType=string(startType);row.BudgetCalls=budget;
    row.HasCoarseFeasible=false;row.Mass_kg=NaN;row.CoarseRatio=NaN;
    row.FineStatus="not-attempted";row.FineFeasible=false;row.FineRatio=NaN;
    row.SearchSeconds=NaN;row.InvocationSearchSeconds=NaN;row.SearchSolverSeconds=NaN;
    row.FineSeconds=0;row.Termination="not-started";
    row.SearchCalls=NaN;row.SearchFailedCalls=NaN;row.SearchInterruptedCalls=NaN;
    row.SearchCacheHits=NaN;row.FineCalls=0;row.FineInterruptedCalls=0;
    row.TotalEnvelopeCalls=NaN;row.CostComplete=false;
else
    row.FixedMass_kg=NaN;row.FixedRatio=NaN;row.FixedFeasible=false;
    row.Strength=NaN;row.Stability=NaN;row.Fatigue=NaN;row.Drift_mm=NaN;
    row.EnvelopeStatus="not-attempted";row.DiagnosticStatus="not-attempted";
    row.EnvelopeSeconds=0;row.DiagnosticSeconds=0;
    row.DiagnosticLoadCase=NaN;row.DiagnosticAngle_deg=NaN;row.DiagnosticSelection="not-selected";
    row.DiagnosticCompression_N=NaN;row.DiagnosticBending_Nmm=NaN;
    row.AxialGravityTranslationScale_mm=NaN;row.TransverseGravityTranslationScale_mm=NaN;
    row.AxialGravityRotationScale_rad=NaN;row.TransverseGravityRotationScale_rad=NaN;
    row.EquilibriumResidual=NaN;row.EnvelopeCalls=0;row.DiagnosticCalls=0;row.EnvelopeInterruptedCalls=0;row.DiagnosticInterruptedCalls=0;row.CostComplete=false;
end
end

