function context=core_mechanics_context(stageRoot)
root=core_setup_paths(stageRoot);protocol=fullfile(stageRoot,'checks','mechanics','mechanics_protocol.txt');base=initial_stability_cache_context(root,protocol);
code=fullfile(stageRoot,'code','mechanics');files=[dir(fullfile(code,'*.m'));dir(fullfile(code,'*.py'));dir(fullfile(code,'*.json'))];[~,order]=sort({files.name});files=files(order);manifest=cell(numel(files),2);
for j=1:numel(files),manifest(j,:)={files(j).name,study_sha256(fullfile(code,files(j).name),true)};end
context=struct('Schema',2,'VendorContext',base,'SourceManifest',{manifest},'ConfigSHA256',study_sha256(fullfile(code,'mechanics_config.json'),true),'MATLAB',version,'Computer',computer);
context.SHA256=study_sha256(jsonencode(context));
end
