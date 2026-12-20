function row=study_fixed_job(caseRow,phase,sourceSignature)

P=study_paths();if nargin<3,[sourceSignature,~]=study_source_signature();end
row=study_job_row('fixed',caseRow,"",0,phase);out=fullfile(P.Results,phase,char(caseRow.CaseID));
if ~isfolder(out),mkdir(out);end
file=fullfile(out,'fixed_result.mat');stateFile=fullfile(out,'fixed_state.mat');
cfg=study_case_config(caseRow,1);
signature=study_sha256(jsonencode(struct('Schema','study_checks-fixed-2','Case',table2struct(caseRow), ...
    'Config',cfg,'Source',sourceSignature,'Role','commonRoleMid'),ConvertInfAndNaN=false));
if isfile(file)
    A=load(file,'signature','row','Completion');
    assert(isfield(A,'Completion')&&A.Completion.Terminal&&A.row.Terminal,'study:IncompleteFixedCache','No valid terminal marker.');
    assert(strcmp(A.signature,signature),'study:FixedCacheMismatch','Fixed input signature differs.');
    row=A.row;return;
end
model=lt_build_model(cfg);sections=lt_section_library(cfg);
sectionIDs=study_common_role_start(model,sections,'commonRoleMid');
envelope=[];diagnostic=[];Pending="";
if isfile(stateFile)
    A=load(stateFile,'signature','row','envelope','diagnostic','Pending');
    assert(strcmp(A.signature,signature),'study:FixedStateMismatch','Fixed state inputs differ.');
    row=A.row;envelope=A.envelope;diagnostic=A.diagnostic;
    if A.Pending=="envelope",row.EnvelopeInterruptedCalls=row.EnvelopeInterruptedCalls+1;end
    if A.Pending=="diagnostic",row.DiagnosticInterruptedCalls=row.DiagnosticInterruptedCalls+1;end
end
if isempty(envelope)
    t=tic;
    try
        row.FixedMass_kg=lt_compute_mass(model,sections,sectionIDs,cfg.Material);
        row.EnvelopeCalls=row.EnvelopeCalls+1;row.EnvelopeStatus="running";Pending="envelope";persistState();
        envelope=lt_analyze_envelope(model,sections,sectionIDs,cfg,'full');
        row.EnvelopeSeconds=row.EnvelopeSeconds+toc(t);Pending="";
        row.FixedRatio=envelope.MaxConstraintRatio;row.FixedFeasible=lt_envelope_feasible(envelope,cfg);
        M=envelope.MemberTable;row.Strength=max(M.StrengthUtilization);row.Stability=max(M.StabilityUtilization);
        row.Fatigue=envelope.MaxFatigueDamage;row.Drift_mm=envelope.MaximumTopHorizontalDisplacement_mm;
        if row.FixedFeasible,row.EnvelopeStatus="feasible";else,row.EnvelopeStatus="infeasible";end
        persistState();
    catch ME
        row.EnvelopeSeconds=row.EnvelopeSeconds+toc(t);Pending="";row.EnvelopeStatus="analysis-failure";
        row.FailureIdentifier=string(ME.identifier);row.FailureMessage=string(ME.message);
    end
end
if row.EnvelopeStatus~="analysis-failure" && isempty(diagnostic)
    loadCase=envelope.GoverningConstraint.LoadCase;angle=envelope.GoverningConstraint.AngleDeg;
    row.DiagnosticSelection="sampled-global-governing-constraint";
    if ~isfinite(loadCase)||loadCase<1||loadCase>size(cfg.Load.Matrix,1)
        loadCase=min(10,size(cfg.Load.Matrix,1));row.DiagnosticSelection="predefined-fallback-load-no-unique-static-governing-case";
    end
    if ~isfinite(angle),angle=0;row.DiagnosticSelection=row.DiagnosticSelection+";fallback-angle-zero";end
    row.DiagnosticLoadCase=loadCase;row.DiagnosticAngle_deg=angle;t=tic;
    try
        row.DiagnosticCalls=row.DiagnosticCalls+1;row.DiagnosticStatus="running";Pending="diagnostic";persistState();
        diagnostic=lt_gravity_diagnostic(cfg,sectionIDs,loadCase,angle);
        row.DiagnosticSeconds=row.DiagnosticSeconds+toc(t);Pending="";
        row.DiagnosticCompression_N=diagnostic.Summary.MaxCompressionForce_N;
        row.DiagnosticBending_Nmm=diagnostic.Summary.MaxBendingMoment_Nmm;
        U=reshape(diagnostic.Derivative.Displacements,6,[],2);
        row.AxialGravityTranslationScale_mm=max(abs(U(1:3,:,1)),[],'all');
        row.TransverseGravityTranslationScale_mm=max(abs(U(1:3,:,2)),[],'all');
        row.AxialGravityRotationScale_rad=max(abs(U(4:6,:,1)),[],'all');
        row.TransverseGravityRotationScale_rad=max(abs(U(4:6,:,2)),[],'all');
        row.EquilibriumResidual=diagnostic.Response.MaximumEquilibriumResidual;
        row.DiagnosticStatus="completed-linear-tangents";
    catch ME
        row.DiagnosticSeconds=row.DiagnosticSeconds+toc(t);Pending="";row.DiagnosticStatus="analysis-failure";
        row.FailureIdentifier=string(ME.identifier);row.FailureMessage=string(ME.message);
    end
end
row.Terminal=true;row.CostComplete=true;
if row.EnvelopeStatus=="analysis-failure",row.JobStatus="fixed-analysis-failure";
elseif row.DiagnosticStatus=="analysis-failure",row.JobStatus="diagnostic-analysis-failure";
elseif row.FixedFeasible,row.JobStatus="fixed-feasible";
else,row.JobStatus="fixed-infeasible";end
Completion=struct('Schema','study_checks-terminal-2','Terminal',true,'SourceSignature',sourceSignature);
study_atomic_save(file,struct('signature',signature,'cfg',cfg,'model',model,'sections',sections, ...
    'sectionIDs',sectionIDs,'envelope',envelope,'diagnostic',diagnostic,'row',row,'Completion',Completion));
writetable(row,fullfile(out,'fixed_summary.csv'));
if ~isempty(envelope),writetable(envelope.MemberTable,fullfile(out,'fixed_members.csv'));end
    function persistState()
        study_atomic_save(stateFile,struct('signature',signature,'row',row,'envelope',envelope,'diagnostic',diagnostic,'Pending',Pending));
    end
end
