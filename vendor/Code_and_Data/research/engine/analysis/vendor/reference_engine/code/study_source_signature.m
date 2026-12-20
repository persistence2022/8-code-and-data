function [sig,T]=study_source_signature()



P=study_paths();
files=[dir(fullfile(P.Vendor,'src','*.m'));dir(fullfile(P.Code,'optimization','*.m'));dir(fullfile(P.Code,'mechanics','*.m'))];
core=dir(fullfile(P.Code,'study_*.m'));
files=[files;core;dir(fullfile(P.Code,'analysis_certified_bound.m'))];names=string({files.name});
files=files(~startsWith(names,'test_')&~startsWith(names,'run_'));
relative=strings(numel(files),1);hash=relative;
for i=1:numel(files)
    path=fullfile(files(i).folder,files(i).name);
    relative(i)=strrep(string(erase(path,[P.Stage filesep])),filesep,'/');
    hash(i)=string(study_sha256(path,true));
end
T=table(relative,hash,'VariableNames',{'SourceFile','SHA256'});
books={'Markov_matrices.xlsx','Tubular.xlsx'};
for i=1:numel(books)
    path=fullfile(P.Vendor,'data',books{i});
    T(end+1,:)={strrep(string(erase(path,[P.Stage filesep])),filesep,'/'),string(study_sha256(path,true))};
end
T=sortrows(T,'SourceFile');sig=study_sha256(jsonencode(table2struct(T)));
end

