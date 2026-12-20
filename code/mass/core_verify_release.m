function receipt=core_verify_release(stageRoot)

f=fullfile(stageRoot,'checks','release_manifest.csv');assert(isfile(f),'study:ReleaseManifestMissing','The release inventory is missing.');
T=readtable(f,'TextType','string');
for j=1:height(T)
 p=fullfile(stageRoot,T.Path(j));assert(isfile(p),'study:ReleaseFileMissing','%s',p);
 assert(strcmp(core_file_hash(p),T.SHA256(j)),'study:ReleaseByteMismatch','%s',T.Path(j));
end
receipt=struct('Pass',true,'VerifiedFiles',height(T),'MATLAB',version,'Scope','SHA256 and byte-count verification of the supplied files.');disp(receipt);
end
