function build_figure04_domain

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
out=fullfile(stage,'figures','F04_new_domain_bounds');data=fullfile(out,'data');
T=readtable(fullfile(data,'geometry_registry.csv'),'TextType','string');
Q=readtable(fullfile(data,'outer_blocks.csv'),'TextType','string');
assert(height(T)==48&&height(Q)==8);assert(numel(unique(T.FamilyID))==24);
assert(all(T.CataloguePossible));
W=180;H=187;B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];P=[.467 .333 .557];ink=[.09 .14 .18];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 H/10],...
 'PaperUnits','centimeters','PaperPosition',[0 0 W/10 H/10],'PaperSize',[W/10 H/10],...
 'Renderer','painters','Name','F04 New geometry and discrete lower bounds','NumberTitle','off');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,...
 'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5);
canvas=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],'Visible','off');hold(canvas,'on');
label(3,183,'a  Eight blocks of outer geometry',10,'bold',ink);
label(93,183,'b  Integer panels and attained angles',10,'bold',ink);
ax=axes(f,'Position',[.09 .73 .355 .19]);hold(ax,'on');
id=Q.Partition=="development";
p1=plot(ax,Q.Db_mm(id)/1000,Q.Eta(id),'s','Color',G,'MarkerFaceColor',G,'MarkerSize',5,'LineStyle','none');
p2=plot(ax,Q.Db_mm(~id)/1000,Q.Eta(~id),'o','Color',P,'MarkerFaceColor','w','MarkerSize',5,'LineStyle','none');
for j=1:height(Q)
 text(ax,Q.Db_mm(j)/1000+.14,Q.Eta(j)+.012,Q.BlockID(j),'FontSize',8,'Color',ink);
end
xlim(ax,[26 35]);ylim(ax,[.43 .72]);xticks(ax,[27 29 31 33 35]);yticks(ax,[.45 .5 .55 .6 .65 .7]);
xlabel(ax,'Base circumdiameter, D_b (m)','FontSize',9);ylabel(ax,'Taper ratio, \eta','FontSize',9);styleax(ax);
plot(canvas,5,175,'s','Color',G,'MarkerFaceColor',G,'MarkerSize',4);
label(8,175,'Development (4)',8,'normal',ink);
plot(canvas,47,175,'o','Color',P,'MarkerFaceColor','w','MarkerSize',4);
label(50,175,'Evaluation (4)',8,'normal',ink);

ax=axes(f,'Position',[.59 .73 .37 .19]);hold(ax,'on');
patch(ax,[2.5 7.5 7.5 2.5],[40 40 50 50],[.92 .97 .94],'EdgeColor','none');
q=T.Topology==1;
p1=plot(ax,T.Nseg(q),T.ActualFaceAngle_deg(q),'o','Color',B,'MarkerFaceColor',B,'MarkerSize',4,'LineStyle','none');
p2=plot(ax,T.Nseg(~q),T.ActualFaceAngle_deg(~q),'^','Color',O,'MarkerFaceColor','w','MarkerSize',4,'LineStyle','none');
xlim(ax,[2.5 7.5]);ylim(ax,[35 75]);xticks(ax,3:7);yticks(ax,[40 50 60 70]);
xlabel(ax,'Panel count, N','FontSize',9);ylabel(ax,'Angle projected on a face (deg)','FontSize',9);styleax(ax);
legend(ax,[p1 p2],{'X3','\Lambda'},'Location','northeast','Box','off','FontSize',8.5,'AutoUpdate','off');
label(3,121,'c  Three admissible N values per block: necessary mass lower bounds',10,'bold',ink);
label(3,114,'Lines connect choices and diamonds mark min_N L for each topology and block.',8.5,'normal',ink);
lims=[floor(min(T.LowerBound_kg)/10000)*10,ceil(max(T.LowerBound_kg)/10000)*10];
for j=1:8
 row=ceil(j/4);col=mod(j-1,4)+1;
 pos=[.08+(col-1)*.235,.365-(row-1)*.235,.18,.17];
 ax=axes(f,'Position',pos);hold(ax,'on');
 for k=1:2
  tp=[1 4];colors={B,O};
  q=sortrows(T(T.BlockID==Q.BlockID(j)&T.Topology==tp(k),:),'Nseg');
  assert(height(q)==3);
  plot(ax,q.Nseg,q.LowerBound_kg/1000,'-o','Color',colors{k},'MarkerSize',3,'LineWidth',.85,'MarkerFaceColor','w');
  [v,ii]=min(q.LowerBound_kg/1000);plot(ax,q.Nseg(ii),v,'d','Color',colors{k},'MarkerFaceColor',colors{k},'MarkerSize',5);
 end
 xlim(ax,[min(q.Nseg)-.3,max(q.Nseg)+.3]);ylim(ax,lims);xticks(ax,q.Nseg);yticks(ax,40:40:lims(2));
 title(ax,Q.BlockID(j),'FontSize',9,'FontWeight','bold','Color',ink);
 if col==1,ylabel(ax,'Lower bound (t)','FontSize',8.5);end
 if row==2,xlabel(ax,'N','FontSize',8.5);end
 styleax(ax);ax.FontSize=8;
end
label(3,8,'Necessary mass lower bounds for development and evaluation blocks of outer geometry.',8,'normal',[.4 .4 .4]);
savefig(f,fullfile(out,'F04_new_domain_bounds.fig'));
exportgraphics(f,fullfile(out,'F04_new_domain_bounds_matlab_vector.pdf'),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(out,'F04_new_domain_bounds.svg'),'-dsvg','-painters');
print(f,fullfile(out,'F04_new_domain_bounds_preview.png'),'-dpng','-r180');
texts=findall(f,'Type','text');fs=arrayfun(@(h)get(h,'FontSize'),texts);fs=fs(fs>0);
receipt=struct('MATLAB',version,'FigureID','F04','FinalSize_mm',[W H],...
 'NativeGraphicsObjects',numel(findall(f)),'TextObjects',numel(texts),...
 'PatchObjects',numel(findall(f,'Type','patch')),'LineObjects',numel(findall(f,'Type','line')),...
 'ImageObjects',numel(findall(f,'Type','image')),'MinFont_pt',min(fs));
receipt.ScientificData='Geometry blocks and minimum catalogue mass bounds.';
receipt.Summary=struct('OuterBlocks',8,'PairedCases',24,'TopologyCases',48);
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',receipt.FinalSize_mm),PrettyPrint=true));fclose(fid);
close(f);f=openfig(fullfile(out,'F04_new_domain_bounds.fig'),'invisible');assert(isempty(findall(f,'Type','image')));close(f);disp(receipt);
 function label(x,y,s,sz,wt,col)
 text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,'Color',col,'Interpreter','tex','VerticalAlignment','middle');
 end
end
function styleax(ax)
 ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=8.5;
 ax.XGrid='off';ax.YGrid='on';ax.GridColor=[.75 .78 .8];ax.GridAlpha=.3;ax.Layer='top';
end
