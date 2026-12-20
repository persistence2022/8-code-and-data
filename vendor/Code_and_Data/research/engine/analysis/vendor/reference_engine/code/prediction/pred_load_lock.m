function B=pred_load_lock(value)
if isstruct(value),B=value;else,A=load(value,'Bundle');B=A.Bundle;end
assert(isfield(B,'Status')&&B.Status=="trained",'Prediction:Untrained','No completed trained model.');
assert(strcmp(B.ModelSHA256,pred_sha256(jsonencode(B.Payload,ConvertInfAndNaN=false))), ...
 'Prediction:ModelLockMismatch','Model payload differs from its recorded SHA256.');
[current,~]=pred_source_signature();
assert(strcmp(current,B.Payload.PredictionSourceSHA256),'Prediction:SourceChanged','Prediction source changed since model lock.');
end
