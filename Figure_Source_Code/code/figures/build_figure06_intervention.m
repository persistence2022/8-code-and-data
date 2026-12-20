function build_figure06_intervention

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
out=fullfile(stage,'figures','F06_cross_intervention');data=fullfile(out,'data');
E=readtable(fullfile(data,'endpoint_contrasts.csv'),'TextType','string');
T=readtable(fullfile(data,'topology_threshold_ratios.csv'),'TextType','string');
assert(height(E)==4);assert(all(E.ConnectionRelativeEffect_P0>0));
W=180;H=158;B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];P=[.467 .333 .557];ink=[.09 .14 .18];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 H/10],...
 'PaperUnits','centimeters','PaperPosition',[0 0 W/10 H/10],'PaperSize',[W/10 H/10],...
 'Renderer','painters','Name','F06 Controlled connection interventions','NumberTitle','off');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,...
 'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5);
canvas=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],'Visible','off');hold(canvas,'on');
label(3,154,'a  Crossed endpoints isolate two model interventions',10,'bold',ink);
label(3,147,'Elastic stability factor for C005 with fixed sections and the original M2 release convention.',8.5,'normal',ink);
xs=[64 96 128 160];titles={'X3, 0 deg','X3, 30 deg','\Lambda, 0 deg','\Lambda, 30 deg'};
for j=1:4
 col=B;if j>2,col=O;end
 center(xs(j),137,titles{j},9,'bold',col);
end
rowNames={'K_0, P_0','K_{\infty}, P_0','K_0, P_{\infty}','K_{\infty}, P_{\infty}'};
vals=[E.K0_P0 E.KInf_P0 E.K0_PInf E.KInf_PInf]';
for i=1:4
 y=130-(i-1)*8;
 if i==1||i==4,patch(canvas,[3 177 177 3],[y-3.7 y-3.7 y+3.7 y+3.7],[.94 .96 .97],'EdgeColor','none');end
 label(7,y,rowNames{i},9,'normal',ink);
 for j=1:4,center(xs(j),y,sprintf('%.5f',vals(i,j)),9,'normal',ink);end
end
label(3,99,'Shaded rows: equilibrium endpoints. White rows: crossed diagnostic operators.',8,'normal',[.4 .4 .4]);
label(3,91,'b  Direction changes the comparison',10,'bold',ink);
label(95,91,'c  Endpoint intervention effects',10,'bold',ink);

ax=axes(f,'Position',[.09 .225 .38 .30]);hold(ax,'on');
ks=[0 1 10 20 50 Inf];ang=[0 30 -1];colors={B,O,G};marks={'o','^','s'};pp=gobjects(3,1);
for j=1:3
 q=T(T.AngleDeg_minus1TwoAngleMinimum==ang(j)&T.Path=="self-consistent",:);
 assert(isequal(q.OperatorKappa',ks));
 pp(j)=plot(ax,1:6,q.X3OverLambda,['-' marks{j}],'Color',colors{j},'LineWidth',1.05,'MarkerSize',4,'MarkerFaceColor','w');
end
yline(ax,1,':','Color',[.35 .35 .35],'LineWidth',.8);
xlim(ax,[.8 6.2]);ylim(ax,[.45 1.25]);xticks(ax,1:6);xticklabels(ax,{'0','1','10','20','50','\infty'});yticks(ax,[.5 .75 1 1.25]);
xlabel(ax,'Normalized restraint, \kappa (sampled states)','FontSize',9);ylabel(ax,'Stability factor ratio, X3 / \Lambda','FontSize',9);styleax(ax);
legend(ax,pp,{'0 deg','30 deg','minimum of 0 and 30 deg'},'Location','southeast','Box','off','FontSize',8,'AutoUpdate','off');


lbl={'X3, 0 deg','X3, 30 deg','\Lambda, 0 deg','\Lambda, 30 deg'};
ax1=axes(f,'Position',[.625 .225 .16 .30]);hold(ax1,'on');
effect1=100*E.ConnectionRelativeEffect_P0;barh(ax1,1:4,effect1,.55,'FaceColor',G,'EdgeColor','none');
set(ax1,'YDir','reverse','YTick',1:4,'YTickLabel',lbl);xlim(ax1,[0 270]);xticks(ax1,[0 100 200]);ylim(ax1,[.4 4.6]);
xlabel(ax1,{'Restraint at P_0','Change (%)'},'FontSize',8.5);styleax(ax1);ax1.YGrid='off';ax1.XGrid='on';
for j=1:4,text(ax1,effect1(j)+5,j,sprintf('%.2f',effect1(j)),'FontSize',8,'VerticalAlignment','middle');end
ax2=axes(f,'Position',[.835 .225 .13 .30]);hold(ax2,'on');
effect2=100*E.ForceRelativeEffect_K0;barh(ax2,1:4,effect2,.55,'FaceColor',P,'EdgeColor','none');
set(ax2,'YDir','reverse','YTick',1:4,'YTickLabel',{});xlim(ax2,[-3.5 1.2]);xticks(ax2,[-3 0 1]);ylim(ax2,[.4 4.6]);
xlabel(ax2,{'Axial field at K_0','Change (%)'},'FontSize',8.5);styleax(ax2);ax2.YGrid='off';ax2.XGrid='on';xline(ax2,0,'-','Color',[.5 .5 .5],'LineWidth',.6);
for j=1:4
 col=ink;
 if effect2(j)<-1
  al='center';x=effect2(j)/2;col=[1 1 1];
 elseif effect2(j)>=0
  al='left';x=effect2(j)+.12;
 else
  al='right';x=effect2(j)-.12;
 end
 text(ax2,x,j,sprintf('%+.2f',effect2(j)),'FontSize',8.5,'Color',col,'VerticalAlignment','middle','HorizontalAlignment',al);
end
label(3,21,'C005 intervention under LC3 at 0 and 30 degrees.',8,'normal',[.4 .4 .4]);
label(3,15,'Common \kappa gives springs that vary by member. Crossed fields provide auxiliary operator controls.',8,'normal',[.4 .4 .4]);
label(3,9,'Sections and masses are fixed. Lines connect sampled stability factors.',8,'normal',[.4 .4 .4]);
label(3,3.5,'K: elastic connection operator. P: frozen axial field. The original M2 release set is retained.',8,'normal',[.4 .4 .4]);
savefig(f,fullfile(out,'F06_cross_intervention.fig'));
exportgraphics(f,fullfile(out,'F06_cross_intervention_matlab_vector.pdf'),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(out,'F06_cross_intervention.svg'),'-dsvg','-painters');
print(f,fullfile(out,'F06_cross_intervention_preview.png'),'-dpng','-r180');
texts=findall(f,'Type','text');fs=arrayfun(@(h)get(h,'FontSize'),texts);fs=fs(fs>0);
receipt=struct('MATLAB',version,'FigureID','F06','FinalSize_mm',[W H],...
 'NativeGraphicsObjects',numel(findall(f)),'TextObjects',numel(texts),...
 'PatchObjects',numel(findall(f,'Type','patch')),'LineObjects',numel(findall(f,'Type','line')),...
 'ImageObjects',numel(findall(f,'Type','image')),'MinFont_pt',min(fs));
receipt.ScientificData='C005 loading and restraint in two directions.';
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',receipt.FinalSize_mm),PrettyPrint=true));fclose(fid);
close(f);f=openfig(fullfile(out,'F06_cross_intervention.fig'),'invisible');assert(isempty(findall(f,'Type','image')));close(f);disp(receipt);
 function label(x,y,s,sz,wt,col)
 text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,'Color',col,'Interpreter','tex','VerticalAlignment','middle');
 end
 function center(x,y,s,sz,wt,col)
 text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,'Color',col,'Interpreter','tex','VerticalAlignment','middle','HorizontalAlignment','center');
 end
end
function styleax(ax)
 ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=8.5;
 ax.XGrid='off';ax.YGrid='on';ax.GridColor=[.75 .78 .8];ax.GridAlpha=.3;ax.Layer='top';
end
