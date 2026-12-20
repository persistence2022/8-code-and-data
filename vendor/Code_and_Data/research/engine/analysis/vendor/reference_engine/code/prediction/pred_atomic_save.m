function pred_atomic_save(file,S)
parent=fileparts(file);if ~isfolder(parent),mkdir(parent);end
tmp=[tempname(parent) '.mat'];save(tmp,'-struct','S','-v7.3');[ok,msg]=movefile(tmp,file,'f');
if ~ok,error('Prediction:Save','%s',msg);end
end
