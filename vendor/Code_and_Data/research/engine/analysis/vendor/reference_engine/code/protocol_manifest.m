function M=protocol_manifest(files,expected)

if nargin==2
 M=expected;
 for k=1:numel(M)
  assert(isfile(M(k).Path),'Protocol:MissingArtifact','Missing frozen artifact: %s',M(k).Path);
  assert(strcmp(M(k).SHA256,study_sha256(M(k).Path,true)),'Protocol:ArtifactChanged','Frozen artifact changed: %s',M(k).Path);
 end
 return
end
files=cellstr(string(files));M=struct('Path',{},'SHA256',{});
for k=1:numel(files)
 assert(isfile(files{k}),'Protocol:MissingArtifact','Missing required artifact: %s',files{k});
 M(k).Path=files{k};M(k).SHA256=study_sha256(files{k},true);
end
end
