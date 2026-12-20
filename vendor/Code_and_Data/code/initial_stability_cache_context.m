function context=initial_stability_cache_context(root,protocolFile)

relative={};folders={'research_extension/code','research/engine/analysis'};
for j=1:numel(folders)
 files=dir(fullfile(root,folders{j},'**','*.m'));
 for k=1:numel(files)
  full=fullfile(files(k).folder,files(k).name);relative{end+1}=strrep(full(numel(root)+2:end),'\','/');
 end
end
newCode={'initial_initial_stress_stability','initial_augmented_stability_matrix','initial_bracket_stability',...
 'initial_run_stability_matrix','initial_finalize_stability_matrix','initial_stability_cache_context',...
 'initial_stability_cache_identity','initial_stability_cache_io'};
for k=1:numel(newCode),relative{end+1}=['code/' newCode{k} '.m'];end
for id={'C001_T1','C001_T4','C002_T1','C002_T4','C005_T1','C005_T4'}
 relative{end+1}=['research/data/derived/selected_designs/' id{1} '.mat'];
end
vendor='research/engine/analysis/vendor/reference_engine/vendor/LatticeTowerMechanics/data/';
relative=[relative,{[vendor 'Tubular.xlsx'],[vendor 'Markov_matrices.xlsx']}];
relative=sort(unique(relative));manifest=cell(numel(relative),2);
for k=1:numel(relative)
 file=fullfile(root,strrep(relative{k},'/',filesep));assert(isfile(file),'Lattice:CacheMissingInput','Missing input %s',file);
 manifest(k,:)={relative{k},study_sha256(file,true)};
end
context=struct('Schema',1,'MATLAB',version,'Computer',computer,...
 'ProtocolSHA256',study_sha256(protocolFile,true),'SourceAndInputManifest',{manifest});
context.SHA256=study_sha256(jsonencode(context));
end
