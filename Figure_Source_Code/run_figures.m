function receipt=run_figures(mode,outputDirectory)

if nargin<1,mode='verify';end
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'code','figures'));
if nargin<2||isempty(outputDirectory),outputDirectory=fullfile(tempdir,['lattice_figures_' char(java.util.UUID.randomUUID)]);end
if ~isfolder(outputDirectory),mkdir(outputDirectory);end
index=jsondecode(fileread(fullfile(root,'figure_index.json')));
methodologyStem=fullfile(root,'figures','F01_workflow','F01_workflow');
nativeExtensions={'.pptx','.pdf','.emf','.svg'};
for k=1:numel(nativeExtensions)
 asset=[methodologyStem nativeExtensions{k}];assert(isfile(asset),'Figures:Methodology','Missing native methodology asset.');
 if strcmpi(mode,'export'),copyfile(asset,fullfile(outputDirectory,['F01_workflow' nativeExtensions{k}]));end
end
index=index(~strcmp({index.FigureID},'F01'));rows=cell(numel(index),7);
assert(ismember(lower(char(mode)),{'verify','export'}),'Figures:Mode','Use verify or export.');
for j=1:numel(index)
 stem=fullfile(root,index(j).Stem);f=openfig([stem '.fig'],'invisible');
 if ~isappdata(f,'PanelDesignComplete')
 apply_figure_wording(f,index(j).FigureID);apply_publication_style(f,index(j).FigureID);apply_scientific_style(f,index(j).FigureID,root);apply_compact_layout(f,index(j).FigureID);apply_symbol_style(f,index(j).FigureID);apply_publication_numbers(f,index(j).FigureID);apply_panel_design(f,index(j).FigureID,root);
 end
finish_panel_axes(f);
 assert(isempty(findall(f,'Type','image')),'Figures:RasterObject','Expected native graphical objects.');
 tt=findall(f,'Type','text');fs=arrayfun(@(x)x.FontSize,tt);fs=fs(fs>0);
 labels=strings(0,1);for k=1:numel(tt),ss=tt(k).String;if ischar(ss),ss=string({ss});else,ss=string(ss(:));end;labels=[labels;ss(:)];end
 bad=~cellfun('isempty',regexp(cellstr(labels),'(?i)\bStage\s*[0-9]+\b|\bR20[0-9]{2}[ab]\b'));
 assert(~any(bad),'Figures:Content','Unexpected release or declaration text in a figure.');
 assert(min(fs)>=8.5-1e-8,'Figures:Font','Native minimum font must be at least 8.5 points.');
 [~,name]=fileparts(stem);count=numel(findall(f));sz=f.PaperSize*10;
 if strcmpi(mode,'export')
  dest=fullfile(outputDirectory,name);savefig(f,[dest '.fig']);
  exportgraphics(f,[dest '_matlab_vector.pdf'],'ContentType','vector','BackgroundColor','white');
  print(f,[dest '.pdf'],'-dpdf','-painters');print(f,[dest '.emf'],'-dmeta','-painters');print(f,[dest '.svg'],'-dsvg','-painters');
 end
 rows(j,:)={index(j).FigureID,index(j).Label,count,numel(tt),min(fs),sz(1),sz(2)};close(f);
end
T=cell2table(rows,'VariableNames',{'FigureID','PublicationLabel','NativeObjects','TextObjects','MinimumFont_pt','Width_mm','Height_mm'});
writetable(T,fullfile(outputDirectory,'native_figure_checks.csv'));
receipt=struct('Pass',true,'Mode',mode,'NativeFiguresOpened',height(T),'NativeObjects',sum(T.NativeObjects),'RasterObjects',0,'MinimumSourceFont_pt',min(T.MinimumFont_pt),'ScientificSolves',0,'ActualMATLAB',version,'MethodologyNativeFormat','PPTX','MethodologyAssetsChecked',4,'TotalFigureSources',height(T)+1);
fid=fopen(fullfile(outputDirectory,'receipt.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(receipt,PrettyPrint=true));fclose(fid);disp(receipt);
end
