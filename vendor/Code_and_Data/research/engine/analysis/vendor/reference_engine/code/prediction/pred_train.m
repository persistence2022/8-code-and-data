function Bundle=pred_train(pairInput,options,outDir)

o=pred_options(options);assert(o.Purpose=="training",'Prediction:Purpose','Training purpose is required.');
T=pred_read_table(pairInput);allowed="development";if o.AllowPilotTraining,allowed=[allowed "pilot"];end
assert(all(ismember(T.Split,allowed)),'Prediction:ConfirmatoryTraining','Confirmatory or other forbidden labels cannot enter training.');
pred_validate_families(T);pred_validate_targets(T);
assert(all(T.TopologyA==o.TopologyPair(1)&T.TopologyB==o.TopologyPair(2)),'Prediction:PairContext','Ordered topology pair mismatch.');
assert(all(T.TargetBudgetCalls==o.ExpectedBudgetCalls & string(T.TargetContextID)==o.TrainingContextID), ...
 'Prediction:TargetContext','Target budget/context differs from lock options.');
assert(~isfolder(outDir)||isempty(dir(fullfile(outDir,'*')))||~isfile(fullfile(outDir,'training_manifest.csv')), ...
 'Prediction:ExistingTraining','Use a new training directory; existing manifests are immutable.');
if ~isfolder(outDir),mkdir(outDir);end
writetable(T,fullfile(outDir,'training_pair_table.csv'));
sets=pred_feature_sets();allColumns=sets(end).Columns;
assert(all(ismember(allColumns,string(T.Properties.VariableNames))),'Prediction:Features','Declared feature columns missing.');
eligible=T.TargetTrusted & isfinite(T.ObservedMargin) & all(isfinite(T{:,cellstr(allColumns)}),2);
manifest=T(:,{'PairID','FamilyID','Split','TopologyA','TopologyB','Edge','Nseg','Db_mm','Eta','ObservedMargin','TargetStatus','TargetTrusted'});
manifest.UsedForTraining=eligible;manifest.EligibilityReason=repmat("qualified-common-cohort",height(T),1);
manifest.EligibilityReason(~T.TargetTrusted|~isfinite(T.ObservedMargin))="unqualified-or-missing-target";
manifest.EligibilityReason(~all(isfinite(T{:,cellstr(allColumns)}),2))= ...
 manifest.EligibilityReason(~all(isfinite(T{:,cellstr(allColumns)}),2))+";missing-declared-feature";
manifest.CVFold=zeros(height(T),1);families=sort(unique(T.FamilyID(eligible)));
[sourceSHA,sourceManifest]=pred_source_signature();writetable(sourceManifest,fullfile(outDir,'prediction_source_manifest.csv'));
Bundle=struct('Status',"not-trained",'CreatedLocal',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')));
if numel(families)<o.MinimumTrainingFamilies
 writetable(manifest,fullfile(outDir,'training_manifest.csv'));
 Bundle.Status="insufficient-qualified-families";Bundle.QualifiedFamilies=numel(families);
 Bundle.RequiredFamilies=o.MinimumTrainingFamilies;Bundle.Options=o;
 pred_atomic_save(fullfile(outDir,'training_not_completed.mat'),struct('Bundle',Bundle));return;
end

foldCount=min(o.Folds,numel(families));familyFold=1+mod((0:numel(families)-1)',foldCount);
for i=1:numel(families),manifest.CVFold(eligible&T.FamilyID==families(i))=familyFold(i);end
writetable(manifest,fullfile(outDir,'training_manifest.csv'));
U=T(eligible,:);fold=manifest.CVFold(eligible);y=U.ObservedMargin;
scores=table();audits=table();Models=struct([]);oof=manifest(:,{'PairID','FamilyID','Split','UsedForTraining','CVFold','ObservedMargin'});
for m=1:numel(sets)
 X=U{:,cellstr(sets(m).Columns)};candidateOOF=nan(height(U),8);candidateScore=nan(8,1);
 basisFor=strings(8,1);lambdaFor=zeros(8,1);candidate=0;
 for b=1:numel(o.Bases)
  for l=1:numel(o.Lambdas)
   candidate=candidate+1;basisFor(candidate)=o.Bases(b);lambdaFor(candidate)=o.Lambdas(l);
   for f=1:foldCount
    train=fold~=f;test=fold==f;
    assert(isempty(intersect(unique(U.FamilyID(train)),unique(U.FamilyID(test)))),'Prediction:GroupLeak','Family leakage in CV.');
    M=pred_fit(X(train,:),y(train),U.FamilyID(train),o.Lambdas(l),o.Bases(b));
    candidateOOF(test,candidate)=pred_apply(M,X(test,:));
    a=table(string(sets(m).Name),candidate,f,strjoin(unique(U.FamilyID(train)),';'), ...
     strjoin(unique(U.FamilyID(test)),';'),sum(train),sum(test),string(jsonencode(M.Mean)),string(jsonencode(M.Scale)), ...
     'VariableNames',{'Model','Candidate','Fold','TrainFamilies','HeldoutFamilies','TrainingRows','HeldoutRows','TrainMean','TrainScale'});
    audits=[audits;a];
   end
   w=pred_group_weights(U.FamilyID);candidateScore(candidate)=sum(w.*abs(candidateOOF(:,candidate)-y));
   q=table(string(sets(m).Name),candidate,o.Bases(b),o.Lambdas(l),candidateScore(candidate), ...
    'VariableNames',{'Model','Candidate','Basis','Lambda','TuningFamilyMAE'});
   scores=[scores;q];
  end
 end

 [~,best]=min(candidateScore);
 fit=pred_fit(X,y,U.FamilyID,lambdaFor(best),basisFor(best));
 Models(m).Name=string(sets(m).Name);Models(m).Columns=sets(m).Columns;Models(m).Fit=fit;
 Models(m).SelectedCandidate=best;Models(m).TuningFamilyMAE=candidateScore(best);
 values=nan(height(T),1);values(eligible)=candidateOOF(:,best);oof.(char("OOF_"+string(sets(m).Name)))=values;
end
writetable(scores,fullfile(outDir,'cv_tuning_scores.csv'));writetable(audits,fullfile(outDir,'fold_scaling.csv'));
writetable(oof,fullfile(outDir,'selected_tuning_oof.csv'));
Payload=struct('Schema','pred-ridge-pair','MATLABVersion',version,'Options',o,'Models',Models,'FeatureSets',sets, ...
 'TrainingFamilies',families,'AllInspectedTrainingFamilies',sort(unique(T.FamilyID)), ...
 'TrainingGeometry',unique(T(:,{'FamilyID','Edge','Nseg','Db_mm'})), ...
 'TrainingPairTableFileSHA256',pred_sha256(fullfile(outDir,'training_pair_table.csv'),true), ...
 'TrainingManifestSHA256',pred_sha256(fullfile(outDir,'training_manifest.csv'),true), ...
 'InputPairTableSHA256',pred_sha256(jsonencode(table2struct(T),ConvertInfAndNaN=false)), ...
 'TuningScoresSHA256',pred_sha256(fullfile(outDir,'cv_tuning_scores.csv'),true),'PredictionSourceSHA256',sourceSHA, ...
 'CVInterpretation','Hyperparameter-selection diagnostic; not an independent estimate after selection', ...
 'InferenceScope','Finite purposive held-out geometry families.');
Bundle.Status="trained";Bundle.Payload=Payload;
Bundle.ModelSHA256=pred_sha256(jsonencode(Payload,ConvertInfAndNaN=false));
pred_atomic_save(fullfile(outDir,'model_lock.mat'),struct('Bundle',Bundle));
file=fopen(fullfile(outDir,'model_lock_sha256.txt'),'w');assert(file>=0);fprintf(file,'%s\n',Bundle.ModelSHA256);fclose(file);
end




