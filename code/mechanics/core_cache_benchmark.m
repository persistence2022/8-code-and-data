function receipt=core_cache_benchmark(stageRoot)
core_setup_paths(stageRoot);out=tempname(fullfile(stageRoot,'checks','mechanics'));mkdir(out);file=fullfile(out,'test.mat');
identity=struct('Schema',1,'ContextSHA256','test-context','Configuration','test-only');identity.SHA256=study_sha256(jsonencode(identity));r=struct('TestValue',pi);
initial_stability_cache_io('save',file,identity,r);s=initial_stability_cache_io('load',file,identity);freshAndLoad=isequal(r,s);
bad=identity;bad.Configuration='polluted';bad.SHA256=study_sha256(jsonencode(bad));identityRejected=false;
try,initial_stability_cache_io('load',file,bad);catch e,identityRejected=strcmp(e.identifier,'Lattice:CacheIdentityMismatch');end
f=fopen(file,'a');fwrite(f,uint8(0));fclose(f);contentRejected=false;
try,initial_stability_cache_io('load',file,identity);catch e,contentRejected=strcmp(e.identifier,'Lattice:CacheResultHashMismatch');end
receipt=struct('Pass',freshAndLoad&&identityRejected&&contentRejected,'FreshAndLoad',freshAndLoad,'IdentityPollutionRejected',identityRejected,'BytePollutionRejected',contentRejected,'TestArtifacts',out);
assert(receipt.Pass);core_write_json(fullfile(stageRoot,'checks','mechanics','cache_guard_benchmark.json'),receipt);disp(receipt);
end
