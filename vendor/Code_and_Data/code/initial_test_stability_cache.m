function receipt=initial_test_stability_cache()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(fileparts(root),'checks','mechanics','cache_guard_tests');
if ~isfolder(out),mkdir(out);end
folder=tempname(out);mkdir(folder);reference_paths();
source=fullfile(folder,'fixture_source.txt');writeText(source,'source');
context=struct('SHA256',study_sha256(source,true));o=beam_default_options();o.Kappa=inf;o.Segments=4;
identity=initial_stability_cache_identity(context,'fixture',o,3,30);file=fullfile(folder,'fresh.mat');
r=struct('Sentinel',42,'Description','Synthetic fixture; never a physical FE result');
initial_stability_cache_io('save',file,identity,r);assert(isfile(file)&&isfile([file '.receipt.json']));
hit=initial_stability_cache_io('load',file,identity);assert(isequaln(r,hit));
checks={'fresh_write','validated_cache_hit'};
writeText(source,'source');changedContext=struct('SHA256',study_sha256(source,true));
changed=initial_stability_cache_identity(changedContext,'fixture',o,3,30);
expectError(@()initial_stability_cache_io('load',file,changed),'Lattice:CacheIdentityMismatch');checks{end+1}='changed_source_rejected';
changedOptions=o;changedOptions.Segments=8;changed=initial_stability_cache_identity(context,'fixture',changedOptions,3,30);
expectError(@()initial_stability_cache_io('load',file,changed),'Lattice:CacheIdentityMismatch');checks{end+1}='changed_configuration_rejected';
changed=initial_stability_cache_identity(context,'fixture',o,3,60);
expectError(@()initial_stability_cache_io('load',file,changed),'Lattice:CacheIdentityMismatch');checks{end+1}='changed_direction_rejected';
changedOptions=o;changedOptions.Kappa=NaN;changed=initial_stability_cache_identity(context,'fixture',changedOptions,3,30);
assert(~strcmp(identity.SHA256,changed.SHA256));checks{end+1}='infinity_not_collapsed_to_nan';
fid=fopen(file,'ab');fwrite(fid,uint8(23));fclose(fid);
expectError(@()initial_stability_cache_io('load',file,identity),'Lattice:CacheResultHashMismatch');checks{end+1}='tampered_result_bytes_rejected';
legacy=fullfile(folder,'legacy_without_receipt.mat');save(legacy,'r');
expectError(@()initial_stability_cache_io('load',legacy,identity),'Lattice:CacheMissingReceipt');checks{end+1}='legacy_unidentified_result_rejected';
expectError(@()initial_stability_cache_io('save',file,identity,r),'Lattice:CacheWouldOverwrite');checks{end+1}='existing_evidence_not_overwritten';
receipt=struct('Pass',true,'Checks',{checks},'FixtureDirectory',folder,'Tests',numel(checks),...
 'Scope','Isolated synthetic cache fixtures; no production result or original evidence modified.');
fid=fopen(fullfile(out,'cache_guard_test_receipt.json'),'w');fprintf(fid,'%s',jsonencode(receipt,PrettyPrint=true));fclose(fid);disp(receipt);
end
function writeText(file,value)
fid=fopen(file,'w');fprintf(fid,'%s',value);fclose(fid);
end
function expectError(f,id)
try,f();catch e,assert(strcmp(e.identifier,id),'Lattice:WrongCacheFailure','Unexpected identifier %s',e.identifier);return;end
error('Lattice:CacheRejectionMissing','Expected cache rejection %s was not raised.',id);
end
