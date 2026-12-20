function figure_finish(f,out,stem,sz,scope)

apply_figure_wording(f,stem(1:3));
savefig(f,fullfile(out,[stem '.fig']));
exportgraphics(f,fullfile(out,[stem '_matlab_vector.pdf']),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(out,[stem '.svg']),'-dsvg','-painters');
print(f,fullfile(out,[stem '_preview.png']),'-dpng','-r180');
t=findall(f,'Type','text');fs=arrayfun(@(h)get(h,'FontSize'),t);fs=fs(fs>0);
r=struct('MATLAB',version,'FigureID',stem(1:3),'FinalSize_mm',sz,'NativeGraphicsObjects',numel(findall(f)),...
 'TextObjects',numel(t),'PatchObjects',numel(findall(f,'Type','patch')),'LineObjects',numel(findall(f,'Type','line')),...
 'ImageObjects',numel(findall(f,'Type','image')),'MinFont_pt',min(fs),'ScientificData',scope);
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',r.FinalSize_mm),PrettyPrint=true));fclose(fid);
close(f);f=openfig(fullfile(out,[stem '.fig']),'invisible');assert(isempty(findall(f,'Type','image')));close(f);disp(r);
end
