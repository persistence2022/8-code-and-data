function [context,sources]=core_mass_context(stageRoot)
stageRoot=char(java.io.File(stageRoot).getCanonicalPath());

paths=[dir(fullfile(stageRoot,'code','mass','*.m'));dir(fullfile(stageRoot,'code','mechanics','*.m'));dir(fullfile(stageRoot,'code','mechanics','*.json'));dir(fullfile(stageRoot,'vendor','Code_and_Data','**','*'));dir(fullfile(stageRoot,'protocol','*.json'));dir(fullfile(stageRoot,'inputs','mass','*.mat'));dir(fullfile(stageRoot,'inputs','mass','*.csv'));dir(fullfile(stageRoot,'run_reproduction.m'))];
paths=paths(~[paths.isdir]);sources=struct('Path',{},'SHA256',{});
for j=1:numel(paths)
 f=fullfile(paths(j).folder,paths(j).name);sources(end+1)=struct('Path',erase(f,[stageRoot filesep]),'SHA256',core_file_hash(f));
end
[~,ix]=sort(string({sources.Path}));sources=sources(ix);context=study_sha256(jsonencode(sources),false);
end
