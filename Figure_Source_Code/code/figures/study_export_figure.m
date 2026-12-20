function receipt=study_export_figure(f,stage,folder,stem,wh,scope)

out=fullfile(stage,'figures',folder);if ~isfolder(out),mkdir(out);end
if ~isappdata(f,'PanelDesignComplete')
apply_figure_wording(f,stem(1:3));
publication=apply_publication_style(f,stem(1:3));
if ~isempty(publication),wh=publication.FinalSize_mm;end
apply_scientific_style(f,stem(1:3),stage);
compact=apply_compact_layout(f,stem(1:3));if ~isempty(compact),wh=compact.FinalSize_mm;end
apply_symbol_style(f,stem(1:3));
apply_publication_numbers(f,stem(1:3));
wh=reshape(wh,1,[]);assert(numel(wh)==2);

tx=findall(f,'Type','text');for j=1:numel(tx),if tx(j).FontSize>0&&tx(j).FontSize<8.5,tx(j).FontSize=8.5;end,end
aa=findall(f,'Type','axes');for j=1:numel(aa),if aa(j).FontSize<8.5,aa(j).FontSize=8.5;end,end
apply_panel_design(f,stem(1:3),stage);
else
 wh=f.PaperSize*10;
end
finish_panel_axes(f);
drawnow;assert(isempty(findall(f,'Type','image')),'study:RasterFigure','Quantitative figure contains an image object.');
set(f,'PaperUnits','centimeters','PaperPosition',[0 0 wh/10],'PaperSize',wh/10,'PaperPositionMode','manual');
savefig(f,fullfile(out,[stem '.fig']));
exportgraphics(f,fullfile(out,[stem '_matlab_vector.pdf']),'ContentType','vector','BackgroundColor','white');

set(f,'PaperUnits','centimeters','PaperPosition',[0 0 wh/10],'PaperSize',wh/10,'PaperPositionMode','manual');
print(f,fullfile(out,[stem '.pdf']),'-dpdf','-painters');
print(f,fullfile(out,[stem '.svg']),'-dsvg','-painters');print(f,fullfile(out,[stem '.emf']),'-dmeta','-painters');print(f,fullfile(out,[stem '_preview.png']),'-dpng','-r180');
t=findall(f,'Type','text');fs=arrayfun(@(a)a.FontSize,t);fs=fs(fs>0);
receipt=struct('MATLAB',version,'FigureID',stem,'FinalSize_mm',wh,'NativeGraphicsObjects',numel(findall(f)),'TextObjects',numel(t),'ImageObjects',0,'MinFont_pt',min(fs),'ScientificData',scope,'study',true);
receipt.CanonicalPDF='MATLAB print -dpdf -painters; full declared paper canvas. The exportgraphics tight PDF is retained as a separate raw export.';
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',receipt.FinalSize_mm),PrettyPrint=true));fclose(fid);close(f);
f=openfig(fullfile(out,[stem '.fig']),'invisible');assert(isempty(findall(f,'Type','image')));close(f);
end
