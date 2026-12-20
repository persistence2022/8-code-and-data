function [sha,manifest]=pred_source_signature()
root=fileparts(mfilename('fullpath'));f=dir(fullfile(root,'pred_*.m'));
f=f(~startsWith(string({f.name}),'pred_test'));
manifest=table(string({f.name})',strings(numel(f),1),'VariableNames',{'SourceFile','SHA256'});
for i=1:numel(f),manifest.SHA256(i)=pred_sha256(fullfile(root,f(i).name),true);end
manifest=sortrows(manifest,'SourceFile');sha=pred_sha256(jsonencode(table2struct(manifest)));
end
