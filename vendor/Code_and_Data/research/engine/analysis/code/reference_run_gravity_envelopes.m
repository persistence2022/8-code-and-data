function T=reference_run_gravity_envelopes()



P=reference_paths();planFile=fullfile(P.Config,'mechanism_analysis_plan_initial.json');plan=jsondecode(fileread(planFile));
inputDir=fullfile(P.Data,'gravity_designs_initial');I=readtable(fullfile(inputDir,'input_manifest.csv'),TextType='string');assert(height(I)==12);
out=fullfile(P.Results,'gravity_envelopes');if ~isfolder(out),mkdir(out);end
sourceFiles={fullfile(P.Code,'reference_run_gravity_envelopes.m'),fullfile(P.Code,'reference_envelope_metrics.m'), ...
 fullfile(P.Code,'performance','reference_analyze_envelope_reuse.m'),fullfile(P.Code,'performance','reference_analyze_envelope_kernel.m'), ...
 fullfile(P.Code,'performance','reference_fatigue_cache_identity.m'), ...
 fullfile(P.Code,'performance','reference_reproducible_envelope.m'),planFile};
manifest=protocol_manifest(sourceFiles);[sourceSHA,~]=study_source_signature();
runKey=study_sha256(jsonencode(struct('Schema','gravity-loading','Manifest',manifest,'Source',sourceSHA, ...
 'Inputs',study_sha256(fullfile(inputDir,'input_manifest.csv'),true))));
scales=plan.M2.GravityStates;rows=cell(48,1);referenceRows=cell(12,1);k=0;
for i=1:12
 file=fullfile(P.Stage,I.ImportedInput(i));assert(string(study_sha256(file,true))==I.ImportedInputSHA256(i));
 A=load(file);cfg=study_case_config(A.caseRow,1);cfg.Output.Directory=fullfile(P.Results,'unused_vendor_export');
 assert(isequaln(cfg.Material,A.cfg.Material)&&isequaln(cfg.Geometry,A.cfg.Geometry)&&isequaln(cfg.Section,A.cfg.Section));
 model=A.model;sections=A.sections;ids=A.sectionIDs;
 clear reference_analyze_envelope_reuse
 first=[];last=[];
 for j=1:4
  k=k+1;c=cfg;c.Load.GravityAxialScale=scales(j,1);c.Load.GravityTransverseScale=scales(j,2);
  key=study_sha256(jsonencode(struct('Run',runKey,'Input',I.ImportedInputSHA256(i),'Configuration',c)));
  stem=char(I.CaseID(i)+sprintf('_A%d_T%d',scales(j,1),scales(j,2)));
  resultFile=fullfile(out,[stem '.mat']);receiptFile=fullfile(out,[stem '_receipt.json']);reservation=fullfile(out,[stem '_reservation.mat']);
  if isfile(receiptFile)
   receipt=jsondecode(fileread(receiptFile));assert(strcmp(receipt.Key,key)&&strcmp(receipt.ResultSHA256,study_sha256(resultFile,true)),'Response:GravityCacheMismatch','Completed result context or bytes differ.');
   V=load(resultFile,'envelope','row');envelope=V.envelope;row=V.row;
  else
   assert(~isfile(resultFile)&&~isfile(reservation),'Response:GravityInterrupted','An unreceipted attempt exists. Preserve it and create a separately recorded recovery attempt.');
   study_atomic_save(reservation,struct('Key',key,'Status','reserved','ChargedEnvelopeCalls',1,'StartedLocal',char(datetime('now'))));
   t=tic;failureID="";failureMessage="";envelope=[];CacheAudit=struct();
   try
    [envelope,CacheAudit]=reference_reproducible_envelope(model,sections,ids,c,'full','reuse');seconds=toc(t);
    row=reference_envelope_metrics(envelope);row.Status="completed";
   catch ME
    seconds=toc(t);failureID=string(ME.identifier);failureMessage=string(ME.message);
    row=A.baselineMetrics;names=row.Properties.VariableNames;
    for h=1:numel(names),if isnumeric(row.(names{h})),row.(names{h})(:)=NaN;else,row.(names{h})(:)="";end,end
    row.Status="analysis-failed";
   end
   row.CaseID=I.CaseID(i);row.FamilyID=I.FamilyID(i);row.Topology=I.Topology(i);row.Edge=I.Edge(i);row.Nseg=I.Nseg(i);
   row.GravityAxialScale=scales(j,1);row.GravityTransverseScale=scales(j,2);row.Mass_kg=A.mass;
   row.Seconds=seconds;row.ChargedEnvelopeCalls=1;row.FailureIdentifier=failureID;row.FailureMessage=failureMessage;
   row.FatigueCacheHit=false;row.FatigueSeconds=NaN;row.KeySeconds=NaN;
   if isfield(CacheAudit,'CacheHit'),row.FatigueCacheHit=CacheAudit.CacheHit;row.FatigueSeconds=CacheAudit.FatigueSeconds;row.KeySeconds=CacheAudit.KeySeconds;end
   row.BaselineMetricRelativeError=NaN;
   if ~isempty(envelope)&&j==1
    row.BaselineMetricRelativeError=max(abs(row{1,1:6}-A.baselineMetrics{1,1:6})./max(1,abs(A.baselineMetrics{1,1:6})));
   end
   study_atomic_save(resultFile,struct('envelope',envelope,'row',row,'cfg',c,'sectionIDs',ids,'CacheAudit',CacheAudit,'Key',key));
   receipt=struct('Key',key,'ResultSHA256',study_sha256(resultFile,true),'Status',char(row.Status),'ChargedEnvelopeCalls',1,'Terminal',true);
   writeJSON(receiptFile,receipt);
  end
  rows{k}=row;T=vertcat(rows{1:k});writetable(T,fullfile(out,'envelope_summary.csv'));
  if j==1,first=envelope;elseif j==4,last=envelope;end
  fprintf('S4 gravity %d/48: %s A%d T%d, %s, %.3fs, fatigue cache %d\n',k,I.CaseID(i),scales(j,1),scales(j,2),row.Status,row.Seconds,row.FatigueCacheHit);
 end


 rfile=fullfile(out,char(I.CaseID(i)+"_independent_zero_reference.mat"));
 rreceipt=[rfile '.json'];referenceKey=study_sha256([runKey char(I.ImportedInputSHA256(i)) 'independent-zero-reference']);
 if isfile(rreceipt)
  rj=jsondecode(fileread(rreceipt));assert(strcmp(rj.Key,referenceKey)&&strcmp(rj.ResultSHA256,study_sha256(rfile,true)));
  V=load(rfile,'referenceRow');referenceRow=V.referenceRow;
 else
  assert(~isfile(rfile),'Response:UnreceiptedReference','Preserve unreceipted reference before recovery.');
  zcfg=cfg;zcfg.Load.GravityAxialScale=0;zcfg.Load.GravityTransverseScale=0;
  t=tic;reference=reference_reproducible_envelope(model,sections,ids,zcfg,'full','baseline');referenceSeconds=toc(t);
  exact=isequaln(reference,last);negativeControl=isequaln(reference.Fatigue,first.Fatigue);
  referenceRow=table(I.CaseID(i),exact,negativeControl,referenceSeconds,1, ...
   'VariableNames',{'CaseID','CompleteEnvelopeExactlyEqual','IndependentFatigueExactlyInvariant','ReferenceSeconds','ChargedEnvelopeCalls'});
  study_atomic_save(rfile,struct('reference',reference,'referenceRow',referenceRow,'Key',referenceKey));
  writeJSON(rreceipt,struct('Key',referenceKey,'ResultSHA256',study_sha256(rfile,true),'Terminal',true));
 end
 referenceRows{i}=referenceRow;R=vertcat(referenceRows{1:i});writetable(R,fullfile(out,'independent_reference_checks.csv'));
end
protocol_manifest([],manifest);assert(strcmp(sourceSHA,study_source_signature()),'Response:GravitySourceChanged','Sources changed during intervention analysis.');
T=vertcat(rows{:});R=vertcat(referenceRows{:});
checks=struct('PlannedInterventions',48,'CompletedInterventions',sum(T.Status=="completed"), ...
 'InterventionCalls',sum(T.ChargedEnvelopeCalls),'IndependentReferenceCalls',sum(R.ChargedEnvelopeCalls), ...
 'IndependentCompleteEnvelopeEquality',all(R.CompleteEnvelopeExactlyEqual), ...
 'IndependentFatigueNegativeControl',all(R.IndependentFatigueExactlyInvariant), ...
 'MaxBaselineMetricRelativeError',max(T.BaselineMetricRelativeError,[],'omitnan'), ...
 'FatigueCacheHits',sum(T.FatigueCacheHit),'InvocationSeconds',sum(T.Seconds),'ReferenceSeconds',sum(R.ReferenceSeconds), ...
 'RunKey',runKey,'NoReoptimization',true,'PostEvaluationAnalysis',true);
checks.Pass=checks.CompletedInterventions==48&&checks.IndependentCompleteEnvelopeEquality&&checks.IndependentFatigueNegativeControl&&checks.MaxBaselineMetricRelativeError<1e-9;
writeJSON(fullfile(out,'completion.json'),checks);
study_atomic_save(fullfile(out,'complete.mat'),struct('T',T,'R',R,'checks',checks,'manifest',manifest,'runKey',runKey));
assert(checks.Pass,'Response:GravityVerificationFailed','Retain actual failed checks; do not classify this analysis as complete.');
end
function writeJSON(file,value)
f=fopen(file,'w');assert(f>0);c=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(value,PrettyPrint=true));
end
