function study_atomic_save(file,payload)

parent=fileparts(file);if ~isfolder(parent),mkdir(parent);end
temporary=[tempname(parent) '.mat'];
cleanup=onCleanup(@()removeTemporary(temporary));
save(temporary,'-struct','payload','-v7.3');
[ok,message]=movefile(temporary,file,'f');
if ~ok,error('study:AtomicSave','%s',message);end
end
function removeTemporary(file)
if isfile(file),delete(file);end
end
