function computation_verify_inputs(root,records)
root=char(java.io.File(root).getCanonicalPath());

for j=1:numel(records)
 p=records(j).Path;
 if ~isfile(p),p=fullfile(root,p);end
 assert(isfile(p)&&strcmp(core_file_hash(p),records(j).SHA256),...
  'Reproduction:InputChanged','An input changed during execution: %s',records(j).Path);
end
end
