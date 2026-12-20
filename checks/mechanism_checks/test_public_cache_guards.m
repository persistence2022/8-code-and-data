function result=test_public_cache_guards(stageRoot,source,out)

root=char(java.io.File(stageRoot).getCanonicalPath());addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'));core_setup_paths(root);
current=study_mechanics_context(root);expectedContext=current.SHA256;
if nargin<2||isempty(source),source=fullfile(root,'results','mechanics','biaxial',['formal_' expectedContext(1:16)]);end
assert(isfile(fullfile(source,'formal_receipt.json')),'Reproduction:FreshCampaignRequired','Run the formal campaign with the current code before testing its cache.');
rec=jsondecode(fileread(fullfile(source,'formal_receipt.json')));assert(strcmp(rec.ContextSHA256,expectedContext),'Reproduction:ExecutionContextChanged','Supply a campaign from the current execution context.');
if nargin<3||isempty(out),out=fullfile(root,'results','cache_guard_test',char(java.util.UUID.randomUUID));end
if ~isfolder(out),mkdir(out);end
probe=fullfile(out,'Data and Code');assert(~isfolder(probe),'Reproduction:ExistingProbe','Choose a new cache test output directory.');mkdir(probe);mkdir(fullfile(probe,'code'));copyfile(fullfile(root,'code','mass'),fullfile(probe,'code','mass'));
for j=1:size(current.Manifest,1)
 rel=current.Manifest{j,1};target=fullfile(probe,rel);parent=fileparts(target);if ~isfolder(parent),mkdir(parent);end;copyfile(fullfile(root,rel),target);
end
for rel={'checks/mechanism_checks/smoke_receipt.json','package_files.csv'}
 target=fullfile(probe,rel{1});parent=fileparts(target);if ~isfolder(parent),mkdir(parent);end;copyfile(fullfile(root,rel{1}),target);
end
cache=fullfile(probe,'results','mechanics','biaxial',['formal_' expectedContext(1:16)]);mkdir(cache);
for name={'C005_T1_a030_n4_K2250_K3250_own.mat','C005_T1_a030_n4_K2250_K3250_P0.mat'}
 copyfile(fullfile(source,name{1}),fullfile(cache,name{1}));copyfile(fullfile(source,[name{1} '.receipt.json']),fullfile(cache,[name{1} '.receipt.json']));
end
path(pathdef);addpath(fullfile(probe,'code','mass'),fullfile(probe,'code','mechanics'));core_setup_paths(probe);maxNumCompThreads(4);
c=study_mechanics_context(probe);assert(strcmp(c.SHA256,expectedContext));dest=fullfile(probe,'results','mechanics','biaxial',['formal_' c.SHA256(1:16)]);
first='C005_T1_a030_n4_K2250_K3250_own.mat';second='C005_T1_a030_n4_K2250_K3250_P0.mat';h1=core_file_hash(fullfile(source,first));h2=core_file_hash(fullfile(source,second));
rf=fullfile(dest,[second '.receipt.json']);q=jsondecode(fileread(rf));q.IdentitySHA256=repmat('0',1,64);core_write_json(rf,q);
id1=expected('study:CacheIdentityMismatch');T=readtable(fullfile(dest,'states.csv'),'TextType','string');assert(height(T)==1);assert(strcmp(core_file_hash(fullfile(dest,first)),h1));
f=fopen(fullfile(dest,first),'ab');fwrite(f,uint8(1));fclose(f);id2=expected('study:CacheByteMismatch');
copyfile(fullfile(source,first),fullfile(dest,first));a=load(fullfile(dest,first),'bundle');bundle=a.bundle;bundle.Identity.LoadCase=99;save(fullfile(dest,first),'bundle','-v7.3');q=jsondecode(fileread(fullfile(dest,[first '.receipt.json'])));q.MATSHA256=core_file_hash(fullfile(dest,first));core_write_json(fullfile(dest,[first '.receipt.json']),q);id3=expected('study:CacheEmbeddedIdentity');
file=fullfile(probe,'code','mechanics','study_mechanics_reference.m');original=fileread(file);f=fopen(file,'a');fprintf(f,'\n%% Deliberate identity probe\n');fclose(f);changed=study_mechanics_context(probe);sourceChange=~strcmp(changed.SHA256,c.SHA256);copyfile(fullfile(root,'code','mechanics','study_mechanics_reference.m'),file);assert(sourceChange);
file=fullfile(probe,'results','mass','formal_ac2f878b408768f2','D01_N05_T1','completed.json');records=computation_inputs(probe,{file},true);f=fopen(file,'a');fprintf(f,' ');fclose(f);changed=study_mechanics_context(probe);inputChange=~strcmp(changed.SHA256,c.SHA256);assert(inputChange);
id4='';try,computation_inputs(probe,{file},true);catch e,id4=e.identifier;end;assert(strcmp(id4,'Reproduction:ArchiveBytesChanged'));
id5='';try,computation_verify_inputs(probe,records);catch e,id5=e.identifier;end;assert(~isempty(id5));
assert(strcmp(core_file_hash(fullfile(source,first)),h1)&&strcmp(core_file_hash(fullfile(source,second)),h2));
result=struct('Pass',true,'ActualPublicFormalEntry',true,'PortableCloneIdentityEqual',true,'ContextSHA256',c.SHA256,'ValidFirstStateCacheHit',true,'IdentityRejected',id1,'ByteRejected',id2,'EmbeddedIdentityRejected',id3,'SourceEditChangesContext',sourceChange,'WitnessEditChangesContext',inputChange,'ArchiveLedgerRejectsChangedInput',id4,'AfterExecutionInputGuardRejectsChangedInput',id5,'ScientificSourceUnchanged',true,'ActualMATLAB',version);core_write_json(fullfile(out,'cache_guard_receipt.json'),result);disp(result);
 function id=expected(want)
  id='';try,study_run_mechanics(probe,'formal');catch e,id=e.identifier;end
  assert(strcmp(id,want),'Probe:Unexpected','Expected %s received %s',want,id);
 end
end
