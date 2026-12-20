function identity=reference_fatigue_cache_identity(model,sections,ids,cfg)




here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
src=fullfile(stage,'vendor','reference_engine','vendor','LatticeTowerMechanics','src');
files=dir(fullfile(src,'*.m'));[~,j]=sort({files.name});files=files(j);
sources=strings(numel(files)+3,1);
for k=1:numel(files)
 path=fullfile(src,files(k).name);
 [~,name]=fileparts(path);active=which(name);
 assert(strcmpi(char(java.io.File(active).getCanonicalPath()),char(java.io.File(path).getCanonicalPath())), ...
  'Response:UnexpectedSourcePath','%s resolves outside the frozen baseline.',name);
 sources(k)=string(files(k).name)+":"+sha(path);
end
names={'reference_analyze_envelope_reuse.m','reference_analyze_envelope_kernel.m','reference_fatigue_cache_identity.m'};
for k=1:3,sources(numel(files)+k)=string(names{k})+":"+sha(fullfile(here,names{k}));end
identity.SourceFileSHA256=sources;
identity.MarkovSHA256=sha(cfg.Fatigue.MarkovWorkbook);
identity.InputFileSHA256=struct('Path',{},'SHA256',{});
if isfield(cfg,'Frequency') && isfield(cfg.Frequency,'TubularWorkbook')
 path=char(cfg.Frequency.TubularWorkbook);
 if isfile(path)
  identity.InputFileSHA256(end+1)=struct('Path',char(java.io.File(path).getCanonicalPath()),'SHA256',sha(path));
 else
  identity.InputFileSHA256(end+1)=struct('Path',path,'SHA256','MISSING');
 end
end
identity.Model=model;identity.Sections=sections;identity.SectionIDs=ids;
identity.Configuration=cfg;
for name={'GravityAxialScale','GravityTransverseScale'}
 if isfield(identity.Configuration.Load,name{1})
  identity.Configuration.Load=rmfield(identity.Configuration.Load,name{1});
 end
end
end

function value=sha(path)
f=fopen(path,'rb');assert(f>=0,'Response:HashRead','Cannot read %s.',path);
c=onCleanup(@()fclose(f));
d=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),bytes=fread(f,1048576,'*uint8');d.update(typecast(bytes,'int8'));end
value=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2).',1,[]));
end
