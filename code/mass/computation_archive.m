function folder=computation_archive(root,kind)
root=char(java.io.File(root).getCanonicalPath());

s=jsondecode(fileread(fullfile(root,'inputs','archive_selection.json')));
switch lower(char(kind))
 case 'mass',relative=s.MassDirectory;
 case 'biaxial',relative=s.BiaxialDirectory;
 case 'physical',relative=s.PhysicalSpringsDirectory;
 otherwise,error('Reproduction:ArchiveKind','Unknown archive selection.');
end
folder=fullfile(root,relative);
assert(isfolder(folder),'Reproduction:ArchiveMissing','The selected evidence folder is absent.');
end
