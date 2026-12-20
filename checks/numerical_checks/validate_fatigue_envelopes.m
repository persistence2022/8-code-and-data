function receipt=validate_fatigue_envelopes(stageRoot)
addpath(fullfile(stageRoot,'code','mass'));core_mass_init(stageRoot);out=fullfile(stageRoot,'checks','numerical_checks');
diary(fullfile(out,'envelope_equivalence.log'));guard=onCleanup(@()diary('off'));
ptr=jsondecode(fileread(fullfile(stageRoot,'results','mass','current_run.json')));run=fullfile(stageRoot,'results','mass',['formal_' ptr.Context(1:16)]);
assert(jsondecode(fileread(fullfile(out,'fatigue_kernel_receipt.json'))).Pass);
cases={'D01_N06_T1','D01_N06_T4'};connections=[0 Inf;2500 2500;25000 25000];rows={};details={};
for ci=1:2
 id=cases{ci};a=load(fullfile(stageRoot,'inputs','mass',[id '.mat']));b=load(fullfile(run,id,'completed.mat'),'C');
 for step=[1 .5]
  for cc=1:3
   cfg=core_portable_config(a.caseData);cfg.Analysis.AngleStepDeg=step;o=beam_default_options();o.Segments=1;o.SecondOrder=false;o.AngleStep=step;o.ComputeFatigue=true;
   conn=struct('Mode','physical','K2_kNm',connections(cc,1),'K3_kNm',connections(cc,2));E=prepare_prepare_design(cfg,b.C.NominalIDs,o,conn);E.CaseID=id;
   t=tic;old=core_connection_envelope(E,'full');oldsec=toc(t);t=tic;new=study_connection_envelope(E,'full');newsec=toc(t);
   fields={'MaxUtilization','MaxLoadResponseUtilization','MaxDoverTRatio','MaxConstraintRatio','MaxFatigueDamage','DisplacementConstraintRatio','MaximumEquilibriumResidual','MaximumReducedSolveResidual','MaximumTopHorizontalDisplacement_mm'};err=0;
   for k=1:numel(fields),v=fields{k};er=scaled(old.(v),new.(v));err=max(err,er);details(end+1,:)={id,step,cc,v,er};end
   for group={'MemberTable','GroupTable','TopDisplacement','BaseReaction'}
    name=group{1};A=old.(name);B=new.(name);assert(isequal(size(A),size(B)));
    for k=1:width(A),v=A.Properties.VariableNames{k};if isnumeric(A.(v)),er=scaled(A.(v),B.(v));err=max(err,er);details(end+1,:)={id,step,cc,[name '.' v],er};else,assert(isequaln(A.(v),B.(v)));end;end
   end
   ff={'MemberDamageMy','MemberWorstDamageMy','MemberDamageMz','MemberMyDamageAtCriticalSite','MemberMzDamageAtCriticalSite','MemberTotalDamage','TransferMy_MPa_per_Nmm','TransferMz_MPa_per_Nmm','PermanentMeanStress_MPa'};
   for k=1:numel(ff),v=ff{k};er=scaled(old.Fatigue.(v),new.Fatigue.(v));err=max(err,er);details(end+1,:)={id,step,cc,['Fatigue.' v],er};end
   same=(old.MaxConstraintRatio<=1+1e-6)==(new.MaxConstraintRatio<=1+1e-6);pass=err<=1e-9&&same;
   rows(end+1,:)={id,step,connections(cc,1),connections(cc,2),old.MaxConstraintRatio,new.MaxConstraintRatio,old.MaxFatigueDamage,new.MaxFatigueDamage,err,same,oldsec,newsec,pass};
   fprintf('%s step %.1f k %.0f/%.0f scaled %.3g old %.3fs new %.3fs pass%d\n',id,step,connections(cc,1),connections(cc,2),err,oldsec,newsec,pass);assert(pass);
   clear old new E;
  end
 end
end
T=cell2table(rows,'VariableNames',{'CaseID','AngleStep_deg','K2_kNm','K3_kNm','OriginalMaxRatio','NewMaxRatio','OriginalFatigue','NewFatigue','MaximumScaledDifference','SameDecision','OriginalSeconds','NewSeconds','Pass'});writetable(T,fullfile(out,'envelope_equivalence.csv'));
D=cell2table(details,'VariableNames',{'CaseID','AngleStep_deg','ConnectionIndex','Field','ScaledDifference'});writetable(D,fullfile(out,'envelope_field_checks.csv'));
receipt=struct('Pass',all(T.Pass),'States',height(T),'FieldComparisons',height(D),'MaximumScaledDifference',max(T.MaximumScaledDifference),'MATLAB',version,'AllEnvelopesFresh',true,'ResultCacheUsed',false,'InputWitnesses','Inherited nominal IDs define the fixed inputs for numerical equivalence tests.','TimingScope','Sequential equivalence runs. The first call includes cold Markov import.','FinishedUTC',char(datetime('now','TimeZone','UTC')));
core_writejson(fullfile(out,'envelope_equivalence_receipt.json'),receipt);disp(receipt);
end
function e=scaled(a,b)
assert(isequal(size(a),size(b))&&isequal(isinf(a),isinf(b))&&isequal(isnan(a),isnan(b)),'study:ResponseShape','Numeric response shape/nonfinite state changed.');
ix=isfinite(a)&isfinite(b);e=max(abs(a(ix)-b(ix))./max(1,max(abs(a(ix)),abs(b(ix)))),[],'all');if isempty(e),e=0;end
end
