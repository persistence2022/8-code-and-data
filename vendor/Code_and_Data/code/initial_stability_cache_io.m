function r=initial_stability_cache_io(action,file,identity,r)

receiptFile=[file '.receipt.json'];
switch action
 case 'load'
  assert(isfile(file)&&isfile(receiptFile),'Lattice:CacheMissingReceipt',...
   'Legacy or incomplete cache rejected: both result and identity receipt are required. Use a new output directory.');
  receipt=jsondecode(fileread(receiptFile));
  assert(receipt.Schema==1&&strcmp(receipt.IdentitySHA256,identity.SHA256),...
   'Lattice:CacheIdentityMismatch','Code, inputs, protocol, runtime, case or options differ from cached result.');
  assert(strcmp(receipt.ResultSHA256,study_sha256(file,true)),...
   'Lattice:CacheResultHashMismatch','Cached MAT bytes differ from the recorded result hash.');
  S=load(file,'r','cacheIdentity');
  assert(isfield(S,'cacheIdentity')&&isequaln(S.cacheIdentity,identity),...
   'Lattice:CacheEmbeddedIdentityMismatch','Embedded result identity differs from expected state.');
  r=S.r;
 case 'save'
  assert(~isfile(file)&&~isfile(receiptFile),'Lattice:CacheWouldOverwrite','Fresh computations must not overwrite archived caches.');
  cacheIdentity=identity;temporary=[tempname(fileparts(file)) '.mat'];save(temporary,'r','cacheIdentity');
  receipt=struct('Schema',1,'IdentitySHA256',identity.SHA256,'ContextSHA256',identity.ContextSHA256,...
   'ResultSHA256',study_sha256(temporary,true),'Origin','Fresh calculation with identity recorded at execution',...
   'CreatedUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')));
  movefile(temporary,file);fid=fopen(receiptFile,'w');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
  fprintf(fid,'%s',jsonencode(receipt,PrettyPrint=true));
 otherwise,error('Lattice:CacheAction','Unknown cache action.');
end
end
