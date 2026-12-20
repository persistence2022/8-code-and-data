function [identity,records]=core_geometry_context(stageRoot)

v=dir(fullfile(stageRoot,'vendor','Code_and_Data','**','*'));v=v(~[v.isdir]);
own={'core_mass_prepare.m','core_mass_init.m','core_geometry_context.m','core_cache_manifest.m','core_file_hash.m'};
records=struct('Path',{},'SHA256',{});
for j=1:numel(v),add(fullfile(v(j).folder,v(j).name));end
for j=1:numel(own),add(fullfile(stageRoot,'code','mass',own{j}));end
add(fullfile(stageRoot,'code','mechanics','core_setup_paths.m'));
add(fullfile(stageRoot,'protocol','mass_design_planned.json'));
[~,ix]=sort(string({records.Path}));records=records(ix);identity=study_sha256(jsonencode(records),false);
 function add(p)
  assert(isfile(p),'study:GeometryDependencyMissing','%s',p);
  records(end+1)=struct('Path',erase(p,[stageRoot filesep]),'SHA256',core_file_hash(p));
 end
end
