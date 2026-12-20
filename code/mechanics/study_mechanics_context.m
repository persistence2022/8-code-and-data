function c=study_mechanics_context(stageRoot)
stageRoot=char(java.io.File(stageRoot).getCanonicalPath());
core_setup_paths(stageRoot);files=[dir(fullfile(stageRoot,'code','mechanics','*.m'));...
 dir(fullfile(stageRoot,'code','mechanics','*.py'));dir(fullfile(stageRoot,'code','mechanics','*.json'));...
 dir(fullfile(stageRoot,'vendor','Code_and_Data','**','*'))];files=files(~[files.isdir]);
extra={fullfile(stageRoot,'checks','mechanism_checks','protocol.txt'),fullfile(stageRoot,'inputs','archive_selection.json')};
q=dir(fullfile(stageRoot,'code','mass','computation*.m'));for j=1:numel(q),extra{end+1}=fullfile(q(j).folder,q(j).name);end
for id=["D01_N05_T1" "D01_N05_T4" "D04_N05_T1" "D04_N05_T4"]
 extra{end+1}=fullfile(stageRoot,'inputs','mass',id+'.mat');
 extra{end+1}=fullfile(computation_archive(stageRoot,'mass'),id,'completed.json');
end
paths=arrayfun(@(x)fullfile(x.folder,x.name),files,'UniformOutput',false);paths=[paths(:);extra(:)];paths=sort(string(paths));
manifest=cell(numel(paths),2);
for j=1:numel(paths),rel=extractAfter(paths(j),strlength(string(stageRoot))+1);manifest(j,:)={char(rel),study_mechanics_sha256(char(paths(j)),true)};end
c=struct('Schema',1,'MATLAB',version,'Computer',computer,'Manifest',{manifest});c.SHA256=study_sha256(jsonencode(c));
end
