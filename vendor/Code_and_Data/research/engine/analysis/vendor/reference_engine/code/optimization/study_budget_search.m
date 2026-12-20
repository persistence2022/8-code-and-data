function R=study_budget_search(cfg,options)











if nargin<2,options=struct();end
o=defaults(options);cfg=lt_validate_config(cfg);timer=tic;
sections=lt_section_library(cfg);model=lt_build_model(cfg);
[initialIDs,start]=study_common_role_start(model,sections,o.StartType,o.RoleSectionIDs);
settings=struct('Start',start,'Method','grow-simultaneous-coordinate', ...
    'CoordinateFractions',o.CoordinateFractions,'MaxCoordinateSweeps',o.MaxCoordinateSweeps, ...
    'MaxSimultaneousProposals',o.MaxSimultaneousProposals,'ResizePower',o.ResizePower, ...
    'MinimumAreaFraction',o.MinimumAreaFraction,'MaximumAreaFraction',o.MaximumAreaFraction, ...
    'MinimumResizeStep',o.MinimumResizeStep, ...
    'EvaluationMode',o.EvaluationMode,'EvaluatorID',o.EvaluatorID);
signature=study_search_signature(cfg,settings);
if o.Resume && ~isempty(o.CheckpointPath) && isfile(o.CheckpointPath)
    loaded=load(o.CheckpointPath,'state');S=loaded.state;
    if ~strcmp(S.Signature.SHA256,signature.SHA256)
        error('Sizing:CheckpointSignatureMismatch','Configuration, source, inputs or method changed.');
    end
    if o.BudgetCalls<S.Calls,error('Sizing:BudgetBelowSpent','New budget is below already charged calls.');end
    if S.Pending
        S.Trace(end).AnalysisStatus="interrupted";
        S.Trace(end).FailureIdentifier="Sizing:InterruptedEvaluation";
        S.Trace(end).FailureMessage="Reserved call interrupted before a result was recorded; charged and unresolved.";
        S.Trace(end).ElapsedSeconds=NaN;S.Pending=false;
    end
    if S.TerminationReason=="budget-exhausted" && o.BudgetCalls>S.Calls
        S.TerminationReason="";
    end
else
    if ~o.Resume && ~isempty(o.CheckpointPath) && isfile(o.CheckpointPath)
        error('Sizing:CheckpointExists','Refusing to overwrite an existing checkpoint; use Resume or a new path.');
    end
    S=struct('Schema','budgeted-sizing','Signature',signature,'Start',start, ...
        'Calls',0,'Proposals',0,'Cache',{{}},'Trace',repmat(traceRecord(),0,1), ...
        'Pending',false,'HasFeasible',false,'Best',struct('SectionIDs',[], ...
        'Envelope',[],'Mass_kg',Inf,'SolverCall',NaN),'CurrentIDs',initialIDs, ...
        'CurrentEnvelope',[],'CurrentMass',Inf,'Phase',"grow", ...
        'Sweep',0,'Group',1,'Candidates',[],'Cursor',1,'SweepChanged',false, ...
        'GlobalAttempts',0,'GlobalStep',1, ...
        'AcceptedMoves',0,'TerminationReason',"",'AccumulatedWallSeconds',0);
end
priorWall=S.AccumulatedWallSeconds;
if isempty(o.Evaluator),evaluator=@lt_analyze_envelope;else,evaluator=o.Evaluator;end
persist();
while S.TerminationReason==""
    if S.Calls>=o.BudgetCalls,S.TerminationReason="budget-exhausted";break;end
    if S.Proposals>=o.MaxProposals,S.TerminationReason="proposal-limit";break;end
    if S.Phase=="grow"
        ids=S.CurrentIDs;assessment=evaluate(ids,0);
        if assessment.Fatal,S.TerminationReason="analysis-error";break;end
        if ~assessment.Success,S.TerminationReason="growth-analysis-failure";break;end
        if assessment.Feasible
            S.CurrentEnvelope=assessment.Envelope;S.CurrentMass=assessment.Mass;
            S.Trace(end).Accepted=true;S.Phase="simultaneous";S.Sweep=1;
            S.Group=1;S.Candidates=[];S.Cursor=1;S.SweepChanged=false;
        else
            next=grow(ids,assessment.Envelope);
            if isequal(next,ids),S.TerminationReason="growth-stalled";break;end
            S.CurrentIDs=next;
        end
    elseif S.Phase=="simultaneous"
        if S.GlobalAttempts>=o.MaxSimultaneousProposals || S.GlobalStep<o.MinimumResizeStep
            S.Phase="coordinate";persist();continue;
        end
        ids=simultaneousCandidate();
        if isequal(ids,S.CurrentIDs),S.Phase="coordinate";persist();continue;end
        assessment=evaluate(ids,0);
        S.GlobalAttempts=S.GlobalAttempts+1;
        if assessment.Fatal,S.TerminationReason="analysis-error";break;end
        if assessment.Success && assessment.Feasible && assessment.Mass<S.CurrentMass*(1-1e-12)
            S.CurrentIDs=ids;S.CurrentEnvelope=assessment.Envelope;S.CurrentMass=assessment.Mass;
            S.Trace(end).Accepted=true;S.AcceptedMoves=S.AcceptedMoves+1;S.GlobalStep=1;
        else
            S.GlobalStep=S.GlobalStep/2;
        end
    else
        if S.Group>height(model.Groups)
            if ~S.SweepChanged,S.TerminationReason="proposal-set-stationary";break;end
            S.Sweep=S.Sweep+1;
            if S.Sweep>o.MaxCoordinateSweeps,S.TerminationReason="sweep-limit";break;end
            S.Group=1;S.Candidates=[];S.Cursor=1;S.SweepChanged=false;
        end
        if isempty(S.Candidates)
            S.Candidates=coordinateCandidates(S.Group,S.CurrentIDs(S.Group));S.Cursor=1;
            if isempty(S.Candidates),nextGroup();persist();continue;end
        end
        if S.Cursor>numel(S.Candidates),nextGroup();persist();continue;end
        ids=S.CurrentIDs;ids(S.Group)=S.Candidates(S.Cursor);
        assessment=evaluate(ids,S.Group);
        if assessment.Fatal,S.TerminationReason="analysis-error";break;end
        if assessment.Success && assessment.Feasible && assessment.Mass<S.CurrentMass*(1-1e-12)
            S.CurrentIDs=ids;S.CurrentEnvelope=assessment.Envelope;S.CurrentMass=assessment.Mass;
            S.Trace(end).Accepted=true;S.AcceptedMoves=S.AcceptedMoves+1;
            S.SweepChanged=true;nextGroup();
        else
            S.Cursor=S.Cursor+1;
        end
    end
    persist();
end
persist();
R=struct('HasFeasible',S.HasFeasible,'BestFeasible',S.Best, ...
    'BestFeasibleMass',S.Best.Mass_kg,'BestFeasibleMass_kg',S.Best.Mass_kg, ...
    'TerminationReason',S.TerminationReason,'Start',S.Start,'Signature',S.Signature, ...
    'Trace',struct2table(S.Trace),'AcceptedMoves',S.AcceptedMoves, ...
    'EvaluationCache',{S.Cache},'Scope','Discrete linear-model sampled-direction search; no optimality or infeasibility certificate');
statuses=string({S.Trace.AnalysisStatus});charged=[S.Trace.ChargedCall];
R.Budget=struct('Limit',o.BudgetCalls,'UsedCalls',S.Calls, ...
    'RemainingCalls',max(0,o.BudgetCalls-S.Calls),'EffectiveChargedCost',S.Calls, ...
    'SuccessfulCalls',sum(charged & statuses=="success"), ...
    'FailedCalls',sum(charged & ismember(statuses,["analysis-failure","analysis-error","interrupted"])), ...
    'InterruptedCalls',sum(charged & statuses=="interrupted"), ...
    'CacheHits',sum([S.Trace.CacheHit]),'ExternalCacheReuse',0, ...
    'EvaluationMode',o.EvaluationMode,'ElapsedWallSeconds',S.AccumulatedWallSeconds, ...
    'SolverElapsedSeconds',sum([S.Trace.ElapsedSeconds].*double(charged),'omitnan'), ...
    'Unit','One newly invoked envelope call, including failures; screened skips are logged', ...
    'LoadCasesPerCall',size(cfg.Load.Matrix,1),'DirectionsPerCall',numel(lt_load_angles(cfg)));
if R.HasFeasible,R.FeasibilityStatus="feasible-found";else,R.FeasibilityStatus="unresolved-no-feasible-observed";end
if ~isempty(o.TraceCSVPath),ensureParent(o.TraceCSVPath);writetable(R.Trace,o.TraceCSVPath);end
if o.Verbose
    fprintf('Design %s, %d/%d calls, feasible=%d, best=%.6g kg, %s\n', ...
        o.StartType,S.Calls,o.BudgetCalls,R.HasFeasible,R.BestFeasibleMass,R.TerminationReason);
end

    function assessment=evaluate(ids,group)
        key=sprintf('%d,',ids);S.Proposals=S.Proposals+1;
        r=traceRecord();r.ProposalIndex=S.Proposals;r.StartType=string(o.StartType);
        r.Phase=S.Phase;r.Sweep=S.Sweep;r.GroupID=group;r.SectionIDs=string(key);
        r.Mass_kg=lt_compute_mass(model,sections,ids,cfg.Material);
        r.EvaluationMode=string(o.EvaluationMode);
        r.BestFeasibleMass_kg=S.Best.Mass_kg;
        if S.Phase=="simultaneous",r.ResizeStep=S.GlobalStep;r.ResizePower=o.ResizePower;end
        match=find(cellfun(@(x)strcmp(x.Key,key),S.Cache),1);
        if ~isempty(match)
            c=S.Cache{match};r.CacheHit=true;r.SolverCallIndex=S.Calls;
            r.CacheSourceCall=c.Call;r.AnalysisStatus=c.AnalysisStatus;
            r.FailureIdentifier=c.FailureIdentifier;r.FailureMessage=c.FailureMessage;
            r.ElapsedSeconds=0;assessment=c.Assessment;
        else

            if S.Calls>=o.BudgetCalls,error('Sizing:InternalBudgetViolation','Budget guard failed.');end
            S.Calls=S.Calls+1;r.SolverCallIndex=S.Calls;r.ChargedCall=true;
            r.AnalysisStatus="pending";S.Trace(end+1,1)=r;S.Pending=true;persist();
            t=tic;assessment=struct('Success',false,'Feasible',false, ...
                'Fatal',false,'Envelope',[],'Mass',r.Mass_kg);
            try
                full=evaluator(model,sections,ids,cfg,o.EvaluationMode);
                r.ElapsedSeconds=toc(t);
                [feasible,status]=lt_envelope_feasible(full,cfg);
                assessment.Success=true;assessment.Feasible=feasible;
                assessment.Envelope=compactEnvelope(full);r.AnalysisStatus="success";
                r.MaxConstraintRatio=status.MaxConstraintRatio;r.Feasible=feasible;
                r.FatigueEvaluated=full.FatigueEvaluated;
                if feasible && (~S.HasFeasible || r.Mass_kg<S.Best.Mass_kg*(1-1e-12))
                    S.HasFeasible=true;S.Best=struct('SectionIDs',ids(:), ...
                        'Envelope',full,'Mass_kg',r.Mass_kg,'SolverCall',S.Calls);
                end
            catch ME
                r.ElapsedSeconds=toc(t);r.FailureIdentifier=string(ME.identifier);
                r.FailureMessage=string(ME.message);
                assessment.Fatal=~lt_is_candidate_analysis_failure(ME);
                if assessment.Fatal,r.AnalysisStatus="analysis-error";else,r.AnalysisStatus="analysis-failure";end
            end
            S.Pending=false;
            c=struct('Key',key,'SectionIDs',ids(:),'Call',S.Calls,'Assessment',assessment, ...
                'AnalysisStatus',r.AnalysisStatus,'FailureIdentifier',r.FailureIdentifier, ...
                'FailureMessage',r.FailureMessage);
            S.Cache{end+1}=c;
            S.Trace(end)=r;
        end
        if assessment.Success
            r.Feasible=assessment.Feasible;r.MaxConstraintRatio=assessment.Envelope.MaxConstraintRatio;
            r.FatigueEvaluated=assessment.Envelope.FatigueEvaluated;
        end
        r.BestFeasibleMass_kg=S.Best.Mass_kg;
        if r.CacheHit,S.Trace(end+1,1)=r;else,S.Trace(end)=r;end
        persist();
    end

    function next=grow(ids,envelope)
        next=ids;limit=1+cfg.Optimization.GrowTolerance;
        violated=find(envelope.GroupTable.MaxConstraintRatio>limit);
        globalRatio=max(envelope.DisplacementConstraintRatio,envelope.Modal.ConstraintRatio);
        if globalRatio>limit,violated=(1:height(model.Groups)).';end
        for g=violated(:).'
            value=envelope.GroupTable.MaxConstraintRatio(g);
            mode=envelope.GroupTable.GoverningConstraint(g);
            if any(strcmpi(mode,{'strength','stability','slenderness'}))
                value=envelope.GroupTable.MaxUtilization(g);
            end
            if globalRatio>max(value,limit),value=globalRatio;mode="top-displacement-linear-screen";end
            next(g)=lt_select_upgrade(ids(g),value,mode,sections,cfg);
        end
    end

    function lighter=legalLighter(group,currentID)
        lengths=model.Elements.Length_mm(model.Elements.GroupID==group);
        if model.Groups.MemberClass(group)==1
            K=cfg.Design.EffectiveLengthFactorLeg;lambda=cfg.Design.LegSlendernessLimit;
        else
            K=cfg.Design.EffectiveLengthFactorBrace;lambda=cfg.Design.BraceSlendernessLimit;
        end
        radius=K*max(lengths)/(cfg.Design.UtilizationTarget*(1+cfg.Optimization.GrowTolerance)*lambda);
        lighter=find(sections.Area_mm2<sections.Area_mm2(currentID)*(1-1e-12) ...
            & sections.RadiusGyration_mm>=radius);
    end

    function candidates=coordinateCandidates(group,currentID)
        lighter=legalLighter(group,currentID);
        if isempty(lighter),candidates=[];return;end

        ranks=unique(1+round(o.CoordinateFractions*(numel(lighter)-1)),'stable');
        candidates=lighter(ranks).';
    end

    function ids=simultaneousCandidate()
        ids=S.CurrentIDs;
        ratios=S.CurrentEnvelope.GroupTable.MaxConstraintRatio;
        factors=max(o.MinimumAreaFraction,min(o.MaximumAreaFraction,ratios.^o.ResizePower));
        factors(ratios>=.99)=1;
        factors=1-S.GlobalStep*(1-factors);
        for g=1:numel(ids)
            if factors(g)>=1,continue;end
            candidates=legalLighter(g,ids(g));
            if isempty(candidates),continue;end
            target=sections.Area_mm2(ids(g))*factors(g);
            eligible=candidates(sections.Area_mm2(candidates)>=target);
            if ~isempty(eligible),ids(g)=eligible(1);end
        end
    end

    function nextGroup()
        S.Group=S.Group+1;S.Candidates=[];S.Cursor=1;
    end
    function persist()
        S.AccumulatedWallSeconds=priorWall+toc(timer);
        if isempty(o.CheckpointPath),return;end
        ensureParent(o.CheckpointPath);state=S;
        temporary=[o.CheckpointPath '.tmp.mat'];save(temporary,'state','-v7.3');
        [ok,msg]=movefile(temporary,o.CheckpointPath,'f');
        if ~ok,error('Sizing:CheckpointWrite','%s',msg);end
    end
end

function o=defaults(input)
o=struct('BudgetCalls',48,'StartType','commonRoleMid','CheckpointPath','', ...
    'Resume',false,'RoleSectionIDs',[],'EvaluationMode','screened', ...
    'CoordinateFractions',[.50 .25 .75 0 1],'MaxCoordinateSweeps',4, ...
    'MaxSimultaneousProposals',8,'ResizePower',.5,'MinimumAreaFraction',.55, ...
    'MaximumAreaFraction',.95,'MinimumResizeStep',.125, ...
    'MaxProposals',100000,'TraceCSVPath','','Verbose',false,'Evaluator',[], ...
    'EvaluatorID','native-envelope');
names=fieldnames(input);
for i=1:numel(names)
    if ~isfield(o,names{i}),error('Sizing:UnknownOption','Unknown option %s.',names{i});end
    o.(names{i})=input.(names{i});
end
validateattributes(o.BudgetCalls,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(o.MaxCoordinateSweeps,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(o.MaxProposals,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(o.MaxSimultaneousProposals,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(o.ResizePower,{'numeric'},{'scalar','positive','finite'});
validateattributes(o.MinimumAreaFraction,{'numeric'},{'scalar','>',0,'<',1});
validateattributes(o.MaximumAreaFraction,{'numeric'},{'scalar','>=',o.MinimumAreaFraction,'<',1});
validateattributes(o.MinimumResizeStep,{'numeric'},{'scalar','>',0,'<=',1});
validateattributes(o.CoordinateFractions,{'numeric'},{'vector','>=',0,'<=',1,'finite','nonempty'});
o.StartType=char(o.StartType);o.EvaluationMode=char(o.EvaluationMode);
o.CheckpointPath=char(o.CheckpointPath);o.TraceCSVPath=char(o.TraceCSVPath);
if ~any(strcmp(o.EvaluationMode,{'full','screened'})),error('Sizing:EvaluationMode','Use full or screened.');end
if ~isempty(o.Evaluator) && (~isa(o.Evaluator,'function_handle') || strcmp(o.EvaluatorID,'native-envelope'))
    error('Sizing:EvaluatorIdentity','Injected test evaluator requires its own explicit EvaluatorID.');
end
end
function r=traceRecord()
r=struct('ProposalIndex',0,'SolverCallIndex',0,'ChargedCall',false,'CacheHit',false, ...
    'CacheSourceCall',NaN,'StartType',"",'Phase',"",'Sweep',0,'GroupID',0, ...
    'SectionIDs',"",'Mass_kg',NaN,'MaxConstraintRatio',NaN,'Feasible',false, ...
    'AnalysisStatus',"",'FailureIdentifier',"",'FailureMessage',"", ...
    'ElapsedSeconds',NaN,'EvaluationMode',"",'FatigueEvaluated',false, ...
    'BestFeasibleMass_kg',Inf,'Accepted',false,'ResizeStep',NaN,'ResizePower',NaN);
end
function out=compactEnvelope(e)
fields={'MaxUtilization','MaxDoverTRatio','MaxFatigueDamage', ...
    'DisplacementConstraintRatio','Modal','MaxConstraintRatio','GroupTable','FatigueEvaluated'};
out=struct();for i=1:numel(fields),out.(fields{i})=e.(fields{i});end
end
function ensureParent(file)
p=fileparts(file);if ~isempty(p) && ~isfolder(p),mkdir(p);end
end
