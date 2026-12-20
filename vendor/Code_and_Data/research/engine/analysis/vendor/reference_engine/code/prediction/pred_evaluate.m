function [metrics,familyResults,detail]=pred_evaluate(modelLock,predictions,heldoutPairs,outDir)

B=pred_load_lock(modelLock);T=pred_read_table(heldoutPairs);pred_validate_families(T);pred_validate_targets(T);R=pred_read_table(predictions);
assert(all(T.Split=="confirmatory"),'Prediction:EvaluationSplit','This evaluation requires confirmatory split metadata.');
assert(isempty(intersect(T.FamilyID,B.Payload.AllInspectedTrainingFamilies)), ...
 'Prediction:HeldoutFamilyLeak','An inspected training family entered independent evaluation.');
assert(all(string(R.ModelSHA256)==string(B.ModelSHA256)),'Prediction:PredictionLock','Predictions have a different model SHA.');
assert(all(T.TopologyA==B.Payload.Options.TopologyPair(1)&T.TopologyB==B.Payload.Options.TopologyPair(2)), ...
 'Prediction:PairContext','Evaluation pair differs.');
assert(all(T.TargetBudgetCalls==B.Payload.Options.ExpectedBudgetCalls & string(T.TargetContextID)==B.Payload.Options.TrainingContextID), ...
 'Prediction:TargetContext','Evaluation target rule context differs.');
G=B.Payload.TrainingGeometry;
for i=1:height(T)
 assert(~any(G.Edge==T.Edge(i)&abs(G.Db_mm-T.Db_mm(i))<=2000&abs(G.Nseg-T.Nseg(i))<=1), ...
  'Prediction:HeldoutNeighbourLeak','Heldout geometry violates the 2000 mm / one-segment same-edge embargo.');
end
expected=pred_predict(B,T);models=B.Payload.Models;pred=nan(height(T),numel(models));
for m=1:numel(models)
 for i=1:height(T)
  hit=string(R.Model)==models(m).Name & string(R.PairID)==T.PairID(i);
  assert(nnz(hit)<=1,'Prediction:DuplicatePrediction','Duplicate pair/model prediction.');
  if any(hit)
   assert(string(R.FamilyID(hit))==T.FamilyID(i)&&string(R.Split(hit))==T.Split(i),'Prediction:PredictionMetadata','Prediction family/split mismatch.');
   e=expected.PredictedMargin(expected.Model==models(m).Name&expected.PairID==T.PairID(i));actual=R.PredictedMargin(hit);
   assert((isnan(actual)&&isnan(e))||(isfinite(actual)&&isfinite(e)&&abs(actual-e)<=1e-12*max(1,abs(e))), ...
    'Prediction:PredictionTampered','Prediction differs from the locked model computation.');
   pred(i,m)=actual;
  end
 end
end
trusted=T.TargetTrusted&isfinite(T.ObservedMargin);
common=trusted&all(isfinite(pred),2);tol=B.Payload.Options.SignTolerance;
metrics=table();familyResults=table();detail=table();families=unique(T.FamilyID);
for m=1:numel(models)
 d=T(:,{'PairID','FamilyID','Split','ObservedMargin','TargetTrusted','TargetStatus'});
 d.Model=repmat(models(m).Name,height(T),1);d.PredictedMargin=pred(:,m);
 d.PrimaryScorable=common;d.ModelPredictionAvailable=isfinite(pred(:,m));d.AbsoluteError=nan(height(T),1);
 d.AbsoluteError(common)=abs(pred(common,m)-T.ObservedMargin(common));
 d.SignEligible=common&abs(T.ObservedMargin)>tol;
 d.PredictionNearZero=isfinite(pred(:,m))&abs(pred(:,m))<=tol;
 d.SignCorrect=d.SignEligible&~d.PredictionNearZero&sign(pred(:,m))==sign(T.ObservedMargin);
 d.EvaluationStatus=repmat("primary-common-cohort",height(T),1);
 d.EvaluationStatus(~trusted)="unqualified-or-missing-target";
 d.EvaluationStatus(trusted&~all(isfinite(pred),2))="one-or-more-models-unavailable";
 detail=[detail;d];
 localFamily=table();
 for j=1:numel(families)
  hit=T.FamilyID==families(j);ok=hit&common;signOK=hit&d.SignEligible;
  mae=NaN;if any(ok),mae=mean(d.AbsoluteError(ok));end
  signAcc=NaN;if any(signOK),signAcc=mean(d.SignCorrect(signOK));end
  f=table(families(j),models(m).Name,sum(hit),sum(hit&trusted),sum(ok),sum(hit&d.ModelPredictionAvailable), ...
   mae,sum(signOK),sum(signOK&~d.PredictionNearZero),signAcc,all(common(hit)), ...
   'VariableNames',{'FamilyID','Model','PlannedPairs','QualifiedTargetPairs','ScoredPairs','PredictionPairs', ...
   'MAE','SignEligiblePairs','NonabstainingSignPredictions','SignAccuracyIncludingAbstention','FullyScored'});
  localFamily=[localFamily;f];
 end
 familyResults=[familyResults;localFamily];
 mae=mean(localFamily.MAE,'omitnan');signAcc=mean(localFamily.SignAccuracyIncludingAbstention,'omitnan');
 q=table(models(m).Name,height(T),numel(families),sum(trusted),sum(common),sum(localFamily.ScoredPairs>0), ...
  sum(localFamily.FullyScored),sum(isfinite(pred(:,m))),mae,signAcc,sum(d.SignEligible), ...
  sum(d.SignEligible&d.PredictionNearZero),sum(isfinite(pred(:,m))&abs(pred(:,m))>2), ...
  'VariableNames',{'Model','PlannedPairs','PlannedFamilies','QualifiedTargetPairs','CommonScoredPairs', ...
  'ScoredFamilies','FullyScoredFamilies','PredictionAvailablePairs','PrimaryFamilyMAE', ...
  'FamilySignAccuracyIncludingAbstention','SignEligiblePairs','NearZeroPredictionAbstentions','OutsidePhysicalRangePairs'});
 metrics=[metrics;q];
end
metrics.MAEDifferenceFromGeometry=metrics.PrimaryFamilyMAE-metrics.PrimaryFamilyMAE(1);
if nargin>=4&&strlength(string(outDir))>0
 assert(~isfile(fullfile(outDir,'evaluation_detail.csv')),'Prediction:ExistingEvaluation','Use a new evaluation version.');
 if ~isfolder(outDir),mkdir(outDir);end
 writetable(metrics,fullfile(outDir,'evaluation_metrics.csv'));
 writetable(familyResults,fullfile(outDir,'family_results.csv'));writetable(detail,fullfile(outDir,'evaluation_detail.csv'));
 Evaluation=struct('ModelSHA256',B.ModelSHA256,'Scope','Finite purposive grid; conditional qualified/common-cohort errors; no population CI', ...
  'TargetTableSHA256',pred_sha256(jsonencode(table2struct(T),ConvertInfAndNaN=false)), ...
  'PredictionTableSHA256',pred_sha256(jsonencode(table2struct(R),ConvertInfAndNaN=false)), ...
  'SignTolerance',tol,'UsesOptimizationTargetsOnlyAfterModelLock',true);
 pred_atomic_save(fullfile(outDir,'evaluation_record.mat'),struct('Evaluation',Evaluation,'metrics',metrics,'familyResults',familyResults));
end
end


