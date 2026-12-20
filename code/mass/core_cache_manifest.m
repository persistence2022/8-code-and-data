function receipt=core_cache_manifest(action,folder,identity)

file=fullfile(folder,'cache_identity.json');
files=dir(fullfile(folder,'**','*'));files=files(~[files.isdir]);
records=struct('Path',{},'SHA256',{});
for j=1:numel(files)
 p=fullfile(files(j).folder,files(j).name);[~,~,ext]=fileparts(p);
 if ~ismember(lower(ext),{'.mat','.csv','.json'})||strcmp(p,file),continue;end
 records(end+1)=struct('Path',erase(p,[folder filesep]),'SHA256',core_file_hash(p));
end
[~,ix]=sort(string({records.Path}));records=records(ix);
switch lower(action)
 case 'seal'
  receipt=struct('Schema',2,'Identity',identity,'Files',records,'SealedUTC',char(datetime('now','TimeZone','UTC')));
  core_writejson(file,receipt);
 case 'verify'
  assert(isfile(file),'study:MissingByteReceipt','Scientific cache has no byte receipt.');
  receipt=jsondecode(fileread(file));
  assert(strcmp(receipt.Identity,identity),'study:CacheContextMismatch','Scientific cache context changed.');
  assert(isequal(string({receipt.Files.Path}),string({records.Path})) && isequal(string({receipt.Files.SHA256}),string({records.SHA256})),'study:CacheByteMismatch','Scientific cache files changed or are incomplete.');
 otherwise,error('study:CacheAction','Use seal or verify.');
end
end
