function records=computation_inputs(root,paths,verifyArchive)
root=char(java.io.File(root).getCanonicalPath());

if nargin<3,verifyArchive=false;end
if ischar(paths)||isstring(paths),paths=cellstr(paths);end
expanded=strings(0,1);
for j=1:numel(paths)
 p=char(paths{j});if ~isfile(p)&&~isfolder(p),p=fullfile(root,p);end
 if isfolder(p)
  q=dir(fullfile(p,'**','*'));q=q(~[q.isdir]);
  for k=1:numel(q),expanded(end+1)=string(fullfile(q(k).folder,q(k).name));end
 else
  assert(isfile(p),'Reproduction:InputMissing','Missing required input %s',p);expanded(end+1)=string(p);
 end
end
expanded=sort(unique(expanded));records=struct('Path',{},'SHA256',{});
if verifyArchive,ledger=readtable(fullfile(root,'package_files.csv'),'TextType','string');end
for j=1:numel(expanded)
 p=char(expanded(j));rel=erase(p,[root filesep]);digest=core_file_hash(p);
 if verifyArchive
  q=ledger.RelativePath==string(strrep(rel,filesep,'/'));
  assert(nnz(q)==1,'Reproduction:UnregisteredArchive','Archive input is absent from the supplied byte ledger: %s',rel);
  assert(strcmp(digest,ledger.SHA256(q)),'Reproduction:ArchiveBytesChanged','Archive input bytes differ: %s',rel);
 end
 records(end+1)=struct('Path',rel,'SHA256',digest);
end
end
