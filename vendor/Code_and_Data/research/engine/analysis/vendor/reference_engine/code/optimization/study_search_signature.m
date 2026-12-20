function signature=study_search_signature(cfg,settings)



sourceDir=fileparts(which('lt_analyze_envelope'));
ownDir=fileparts(mfilename('fullpath'));
files=dir(fullfile(sourceDir,'*.m'));
names=sort(string({files.name}));source=struct('Path',{},'SHA256',{});
for i=1:numel(names)
    p=fullfile(sourceDir,names(i));source(end+1)=fileRecord(p);
end
own={'study_budget_search.m','study_common_role_start.m','study_search_signature.m'};
for i=1:numel(own),source(end+1)=fileRecord(fullfile(ownDir,own{i}));end
inputs=struct('Path',{},'SHA256',{});
if isfield(cfg.Fatigue,'MarkovWorkbook') && isfile(cfg.Fatigue.MarkovWorkbook)
    inputs(end+1)=fileRecord(cfg.Fatigue.MarkovWorkbook);
end
if isfield(cfg.Frequency,'TubularWorkbook') && isfile(cfg.Frequency.TubularWorkbook)
    inputs(end+1)=fileRecord(cfg.Frequency.TubularWorkbook);
end
payload=struct('Schema','budgeted-sizing','Config',cfg,'Settings',settings, ...
    'SourceFiles',source,'InputFiles',inputs);
signature=struct('SHA256',hashBytes(unicode2native(jsonencode(payload, ...
    'ConvertInfAndNaN',false),'UTF-8')),'SourceFiles',source,'InputFiles',inputs, ...
    'Settings',settings,'CacheScope','Within this start/search only');
end
function r=fileRecord(p)
fid=fopen(p,'rb');if fid<0,error('Sizing:SignatureRead','Cannot read %s.',p);end
c=onCleanup(@()fclose(fid));bytes=fread(fid,Inf,'*uint8');
r=struct('Path',char(p),'SHA256',hashBytes(bytes));
end
function h=hashBytes(bytes)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(uint8(bytes));
b=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(b,2).',1,[]));
end
