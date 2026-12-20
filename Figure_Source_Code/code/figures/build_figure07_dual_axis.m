function build_figure07_dual_axis

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
out=fullfile(stage,'figures','F07_dual_axis_mechanisms');data=fullfile(out,'data');
T=readtable(fullfile(data,'states.csv'),'TextType','string');
S=readtable(fullfile(data,'directional_summary.csv'),'TextType','string');
Q=readtable(fullfile(data,'paired_threshold_order.csv'),'TextType','string');
assert(sum(T.Purpose=="formal")==552);
W=180;H=173;B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];P=[.467 .333 .557];ink=[.09 .14 .18];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 H/10],...
 'PaperUnits','centimeters','PaperPosition',[0 0 W/10 H/10],'PaperSize',[W/10 H/10],...
 'Renderer','painters','Name','F07 Dual-axis mechanism dependence','NumberTitle','off');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,...
 'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5);
canvas=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],'Visible','off');hold(canvas,'on');
label(3,169,'a  M3 restraint changes the sampled ordering',10,'bold',ink);
label(94,169,'b  Material bending energy by member class',10,'bold',ink);
ax=axes(f,'Position',[.09 .625 .36 .275]);hold(ax,'on');pp=gobjects(2,1);
for j=1:2
 k2=[2500 Inf];cc={G,P};q=sortrows(Q(Q.K2_kNm==k2(j)&Q.FieldTag=="own",:),'K3_kNm');
 assert(height(q)==3);pp(j)=plot(ax,1:3,q.X3OverLambda,'-o','Color',cc{j},'MarkerFaceColor','w','MarkerSize',4,'LineWidth',1.1);
end
yline(ax,1,':','Color',[.4 .4 .4]);xlim(ax,[.8 3.2]);xticks(ax,1:3);xticklabels(ax,{'2500','25 000','\infty'});
xlabel(ax,'Physical k_3 (kN m/rad), sampled states','FontSize',8.5);ylabel(ax,'Ratio of minima, X3 / \Lambda','FontSize',9);styleax(ax);
legend(ax,pp,{'k_2 = 2500','k_2 = \infty'},'Location','best','Box','off','FontSize',8,'AutoUpdate','off');

ax=axes(f,'Position',[.59 .625 .37 .275]);hold(ax,'on');energy=zeros(6,3);ang=zeros(6,1);ids=["C005_T1","C005_T4"];k3=[2500 25000 Inf];
for j=1:3
 for i=1:2
  q=S(S.CaseID==ids(i)&isinf(S.K2_kNm)&S.K3_kNm==k3(j)&S.FieldTag=="own",:);assert(height(q)==1);
  ii=(j-1)*2+i;energy(ii,:)=[q.LegBendingFraction q.BraceBendingFraction q.CrossbarBendingFraction]*100;ang(ii)=q.ControllingAngleDeg;
 end
end
x=[1 2 4 5 7 8];bb=bar(ax,x,energy,.75,'stacked');classColors={[.55 .6 .64],G,P};
for j=1:3,bb(j).FaceColor=classColors{j};bb(j).EdgeColor='none';end
xlim(ax,[.35 8.65]);ylim(ax,[0 112]);yticks(ax,[0 50 100]);xticks(ax,x);xticklabels(ax,{'X3','\Lambda','X3','\Lambda','X3','\Lambda'});
ylabel(ax,'Material bending energy (%)','FontSize',8.5);styleax(ax);
for j=1:6,text(ax,x(j),105,sprintf('%g%c',ang(j),char(176)),'FontSize',8,'HorizontalAlignment','center');end
label(109,100,'2500',8,'normal',ink);label(135,100,'25 000',8,'normal',ink);label(163,100,'\infty',8,'normal',ink);
label(94,94,'k_3 (kN m/rad), with k_2 = \infty',8.5,'normal',ink);
label(3,86,'c  Dominant physical member and its local M2 fraction at fixed directions',10,'bold',ink);
for j=1:3
 xx=100+(j-1)*25;patch(canvas,[xx xx+5 xx+5 xx],[79 79 82 82],classColors{j},'EdgeColor','none');
 names={'Leg','Brace','Crossbar'};label(xx+6,80.5,names{j},8,'normal',ink);
end
label(3,79,'Cell: member ID / local M2 energy share',8,'normal',[.4 .4 .4]);
ks=[0 250 1000 2500 10000 100000 Inf];xl=53;cw=17.2;
for j=1:7
 s=sprintf('%g',ks(j));if isinf(ks(j)),s='\infty';end
 center(xl+(j-.5)*cw,71,s,8.5,'bold',ink);
end
ids=["C005_T1","C005_T1","C005_T4","C005_T4"];angles=[0 30 0 30];
rowNames={'X3, 0 deg','X3, 30 deg','\Lambda, 0 deg','\Lambda, 30 deg'};
for i=1:4
 cy=60-(i-1)*11.5;label(7,cy,rowNames{i},8.5,'bold',ink);
 for j=1:7
  q=T(T.CaseID==ids(i)&T.AngleDeg==angles(i)&T.K2_kNm==ks(j)&isinf(T.K3_kNm)&T.Purpose=="formal"&T.FieldTag=="own",:);assert(height(q)==1);
  x0=xl+(j-1)*cw;col=classColors{q.DominantClass};pale=.18*col+.82*[1 1 1];
  patch(canvas,[x0 x0+cw-1 x0+cw-1 x0],[cy-4.7 cy-4.7 cy+4.7 cy+4.7],pale,'EdgeColor','w','LineWidth',.5);
  center(x0+(cw-1)/2,cy+1.9,sprintf('M%d',q.DominantMember),8,'bold',ink);
  center(x0+(cw-1)/2,cy-2.1,sprintf('%.1f%%',100*q.DominantMemberM2Fraction),8,'normal',ink);
 end
end
label(3,13,'Panel c columns: physical k_2 (kN m/rad), k_3 = \infty. Fractions use material bending energy.',8,'normal',[.4 .4 .4]);
label(3,6,'C005 fixed sections under LC3. Selected modes near the threshold use the labelled directions.',8,'normal',[.4 .4 .4]);
savefig(f,fullfile(out,'F07_dual_axis_mechanisms.fig'));
exportgraphics(f,fullfile(out,'F07_dual_axis_mechanisms_matlab_vector.pdf'),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(out,'F07_dual_axis_mechanisms.svg'),'-dsvg','-painters');print(f,fullfile(out,'F07_dual_axis_mechanisms.emf'),'-dmeta','-painters');print(f,fullfile(out,'F07_dual_axis_mechanisms_preview.png'),'-dpng','-r180');
t=findall(f,'Type','text');fs=arrayfun(@(h)get(h,'FontSize'),t);fs=fs(fs>0);
r=struct('MATLAB',version,'FigureID','F07','FinalSize_mm',[W H],'NativeGraphicsObjects',numel(findall(f)),...
 'TextObjects',numel(t),'PatchObjects',numel(findall(f,'Type','patch')),'LineObjects',numel(findall(f,'Type','line')),'ImageObjects',numel(findall(f,'Type','image')),'MinFont_pt',min(fs),...
 'ScientificData','Fresh C005 fixed-section dual-axis dimensional spring scenarios and material bending diagnostics.');
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',r.FinalSize_mm),PrettyPrint=true));fclose(fid);
close(f);f=openfig(fullfile(out,'F07_dual_axis_mechanisms.fig'),'invisible');assert(isempty(findall(f,'Type','image')));close(f);disp(r);
 function label(x,y,s,sz,wt,col)
 text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,'Color',col,'Interpreter','tex','VerticalAlignment','middle');
 end
 function center(x,y,s,sz,wt,col)
 text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,'Color',col,'Interpreter','tex','VerticalAlignment','middle','HorizontalAlignment','center');
 end
end
function styleax(ax)
 ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=8.5;
 ax.XGrid='off';ax.YGrid='on';ax.XMinorGrid='off';ax.YMinorGrid='off';ax.GridColor=[.75 .78 .8];ax.GridAlpha=.3;ax.Layer='top';
end
