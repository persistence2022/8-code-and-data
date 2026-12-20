function R=pred_predict(modelLock,pairInputs)

B=pred_load_lock(modelLock);T=pred_read_table(pairInputs);models=B.Payload.Models;
assert(all(T.TopologyA==B.Payload.Options.TopologyPair(1)&T.TopologyB==B.Payload.Options.TopologyPair(2)), ...
 'Prediction:PairContext','Ordered topology pair mismatch.');
rows=cell(numel(models),1);
for m=1:numel(models)
 M=models(m);X=T{:,cellstr(M.Columns)};y=pred_apply(M.Fit,X);
 r=T(:,{'PairID','FamilyID','Split'});r.Model=repmat(M.Name,height(T),1);
 r.PredictedMargin=y;r.PredictionStatus=repmat("predicted",height(T),1);
 r.PredictionStatus(~isfinite(y))="unavailable-nonfinite-features";
 r.OutsidePhysicalMarginRange=isfinite(y)&abs(y)>2;
 r.SeenTrainingFamily=ismember(T.FamilyID,B.Payload.AllInspectedTrainingFamilies);
 r.ModelSHA256=repmat(string(B.ModelSHA256),height(T),1);rows{m}=r;
end
R=vertcat(rows{:});
end
