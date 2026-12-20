function build_figure05_physical

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
out=fullfile(stage,'figures','F05_physical_restraint');data=fullfile(out,'data');
T=readtable(fullfile(data,'states.csv'),'TextType','string');
S=readtable(fullfile(data,'directional_summary.csv'),'TextType','string');
A=readtable(fullfile(data,'angular_refinement.csv'),'TextType','string');
assert(sum(T.Purpose=="formal")==552);assert(height(A)==4);
W=180;H=171;B=[0 .447 .698];O=[.835 .369 0];ink=[.09 .14 .18];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 H/10],...
 'PaperUnits','centimeters','PaperPosition',[0 0 W/10 H/10],'PaperSize',[W/10 H/10],...
 'Renderer','painters','Name','F05 Matched physical restraint','NumberTitle','off');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,...
 'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5);
canvas=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],'Visible','off');hold(canvas,'on');
label(3,167,'a  Matched dimensional M2 restraint: equilibrium versus frozen axial field',10,'bold',ink);
ax=axes(f,'Position',[.09 .675 .865 .225]);hold(ax,'on');
ids=["C005_T1","C005_T4"];cols={B,O};tags=["own","P0"];lineStyles={'-o','--s'};pp=gobjects(4,1);kk=0;
for i=1:2
 for j=1:2
  q=sortrows(S(S.CaseID==ids(i)&isinf(S.K3_kNm)&S.K2_kNm>0&isfinite(S.K2_kNm)&S.FieldTag==tags(j),:),'K2_kNm');
  assert(height(q)==5&&all(q.DirectionCount==12));kk=kk+1;
  pp(kk)=semilogx(ax,q.K2_kNm,q.MinimumCriticalUpper,lineStyles{j},'Color',cols{i},'LineWidth',1.1,'MarkerSize',4,'MarkerFaceColor','w');
 end
end
set(ax,'XScale','log');xticks(ax,[250 1000 2500 10000 100000]);xticklabels(ax,{'250','1000','2500','10 000','100 000'});
xlim(ax,[200 140000]);xlabel(ax,'Physical M2 spring, k_2 (kN m/rad), with k_3 = \infty','FontSize',9);
ylabel(ax,'Minimum factor over 12 directions','FontSize',9);styleax(ax);
legend(ax,pp,{'X3 own','X3 frozen P_0','\Lambda own','\Lambda frozen P_0'},'Location','northwest','NumColumns',2,'Box','off','FontSize',8,'AutoUpdate','off');
label(3,99,'b  Directional response with own axial fields',10,'bold',ink);
label(98,99,'c  Targeted angular refinement',10,'bold',ink);
ax=axes(f,'Position',[.09 .25 .405 .25]);hold(ax,'on');pp=gobjects(4,1);kk=0;
for i=1:2
 for j=1:2
  k2=[2500 10000];q=sortrows(T(T.CaseID==ids(i)&T.Purpose=="formal"&T.K2_kNm==k2(j)&isinf(T.K3_kNm)&T.FieldTag=="own",:),'AngleDeg');
  assert(height(q)==12);kk=kk+1;
  pp(kk)=plot(ax,q.AngleDeg,q.CriticalUpper,lineStyles{j},'Color',cols{i},'LineWidth',.95,'MarkerSize',3,'MarkerFaceColor','w');
 end
end
xlim(ax,[0 330]);ylim(ax,[4.5 8]);yticks(ax,[4.5 5 6 7 8]);xticks(ax,[0 90 180 270 330]);xlabel(ax,'Direction (deg)','FontSize',9);ylabel(ax,'Elastic stability factor','FontSize',9);styleax(ax);
legendText={'X3: 2500','X3: 10 000','\Lambda: 2500','\Lambda: 10 000'};
for k=1:4
 xx=16+floor((k-1)/2)*40;yy=92-mod(k-1,2)*5;
 plot(canvas,[xx xx+7],[yy yy],lineStyles{mod(k-1,2)+1},'Color',cols{ceil(k/2)},'MarkerIndices',1,'MarkerSize',3,'LineWidth',.95);
 label(xx+9,yy,legendText{k},8,'normal',ink);
end

A=sortrows(A,{'CaseID','K2_kNm'});ax=axes(f,'Position',[.635 .25 .32 .25]);hold(ax,'on');
labels=cell(4,1);
for j=1:4
 col=B;name='X3';if A.CaseID(j)=="C005_T4",col=O;name='\Lambda';end
 plot(ax,[A.RefinedThreshold(j) A.CoarseThreshold(j)],[j j],'-','Color',[.55 .59 .62],'LineWidth',1.2);
 plot(ax,A.CoarseThreshold(j),j,'o','Color',[.45 .5 .53],'MarkerFaceColor','w','MarkerSize',5);
 plot(ax,A.RefinedThreshold(j),j,'d','Color',col,'MarkerFaceColor',col,'MarkerSize',5);
 code='A';if isinf(A.K2_kNm(j)),code='B';end
 labels{j}=sprintf('%s %s',name,code);
end
set(ax,'YDir','reverse','YTick',1:4,'YTickLabel',labels);ylim(ax,[.5 4.5]);
xlabel(ax,'Sampled minimum factor','FontSize',9);styleax(ax);ax.YGrid='off';ax.XGrid='on';
plot(canvas,105,92,'o','Color',[.45 .5 .53],'MarkerFaceColor','w','MarkerSize',5);label(109,92,'12 directions',8,'normal',ink);
plot(canvas,144,92,'d','Color',B,'MarkerFaceColor',B,'MarkerSize',5);label(148,92,'16 directions',8,'normal',ink);
label(98,24,'A: (2500, \infty) and B: (\infty, 2500) for (k_2, k_3).',8,'normal',[.4 .4 .4]);
label(3,8,'C005 fixed sections under LC3 across the stated spring scenarios and sampled directions.',8,'normal',[.4 .4 .4]);
finish(f,out,'F05_physical_restraint',[W H]);
 function label(x,y,s,sz,wt,col)
 text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,'Color',col,'Interpreter','tex','VerticalAlignment','middle');
 end
end
function styleax(ax)
 ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=8.5;
 ax.XGrid='off';ax.YGrid='on';ax.XMinorGrid='off';ax.YMinorGrid='off';ax.GridColor=[.75 .78 .8];ax.GridAlpha=.3;ax.Layer='top';
end
function finish(f,out,stem,sz)
savefig(f,fullfile(out,[stem '.fig']));exportgraphics(f,fullfile(out,[stem '_matlab_vector.pdf']),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(out,[stem '.svg']),'-dsvg','-painters');print(f,fullfile(out,[stem '.emf']),'-dmeta','-painters');print(f,fullfile(out,[stem '_preview.png']),'-dpng','-r180');
t=findall(f,'Type','text');fs=arrayfun(@(h)get(h,'FontSize'),t);fs=fs(fs>0);
r=struct('MATLAB',version,'FigureID','F05','FinalSize_mm',sz,'NativeGraphicsObjects',numel(findall(f)),...
 'TextObjects',numel(t),'PatchObjects',numel(findall(f,'Type','patch')),'LineObjects',numel(findall(f,'Type','line')),'ImageObjects',numel(findall(f,'Type','image')),'MinFont_pt',min(fs),...
 'ScientificData','Fresh C005 fixed-section physical-restraint scenarios; coarse directions and targeted refinement distinct.');
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',r.FinalSize_mm),PrettyPrint=true));fclose(fid);
close(f);f=openfig(fullfile(out,[stem '.fig']),'invisible');assert(isempty(findall(f,'Type','image')));close(f);disp(r);
end
