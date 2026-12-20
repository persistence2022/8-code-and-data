function signature=core_search_signature(cfg,settings)


sourceDir=fileparts(which('lt_analyze_envelope'));files=dir(fullfile(sourceDir,'*.m'));
names=sort(string({files.name}));source=struct('Path',{},'SHA256',{});
for i=1:numel(names),source(end+1)=record(fullfile(sourceDir,names(i)));end
own={'core_budget_search','study_common_role_start','core_search_signature'};
for i=1:numel(own),source(end+1)=record(which(own{i}));end
inputs=struct('Path',{},'SHA256',{});
if isfile(cfg.Fatigue.MarkovWorkbook),inputs(end+1)=record(cfg.Fatigue.MarkovWorkbook);end
if isfile(cfg.Frequency.TubularWorkbook),inputs(end+1)=record(cfg.Frequency.TubularWorkbook);end
payload=struct('Schema','study-budget-search-1','Config',cfg,'Settings',settings,'SourceFiles',source,'InputFiles',inputs);
signature=struct('SHA256',study_sha256(jsonencode(payload,ConvertInfAndNaN=false),false),'SourceFiles',source,'InputFiles',inputs,'Settings',settings,'CacheScope','One start/search; relocated paths invalidate the cache safely.');
end
function r=record(p)
assert(isfile(p),'study:MissingExecutableDependency','%s',p);r=struct('Path',p,'SHA256',study_sha256(p,true));
end
