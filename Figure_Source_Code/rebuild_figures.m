function receipt=rebuild_figures


root=fileparts(mfilename('fullpath'));addpath(fullfile(root,'code','figures'));
index=jsondecode(fileread(fullfile(root,'figure_index.json')));
index=index(~strcmp({index.FigureID},'F01'));
assert(isfile(fullfile(root,'figures','F01_workflow','F01_workflow.pptx')));
for j=1:numel(index)
 [~,builder]=fileparts(index(j).PlotPrograms{1});feval(builder);
 stem=fullfile(root,index(j).Stem);f=openfig([stem '.fig'],'invisible');
 [folder,name]=fileparts(stem);[~,folderName]=fileparts(folder);
 r=jsondecode(fileread(fullfile(folder,'figure_parameters.json')));
 if ~isappdata(f,'PanelDesignComplete'),apply_figure_wording(f,index(j).FigureID);end
 study_export_figure(f,root,folderName,name,r.FinalSize_mm,'Recreated from the supplied plotting data without scientific solves.');
 fprintf('Recreated %s from local data.\n',index(j).FigureID);
end
receipt=run_figures('verify',fullfile(root,'rebuild_receipt'));
receipt.PlotProgramsExecuted=numel(index);receipt.ScientificSolves=0;
fid=fopen(fullfile(root,'rebuild_receipt','data_rebuild_receipt.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(receipt,PrettyPrint=true));fclose(fid);
end
