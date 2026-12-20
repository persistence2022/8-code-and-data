function build_figure17_modal_paths
stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));out=fullfile(stage,'figures','F17_modal_paths','data');T=readtable(fullfile(out,'spectral_path_modes.csv'),'TextType','string');C=readtable(fullfile(out,'spectral_path_correspondence.csv'),'TextType','string');assert(height(T)==312&&height(C)==48);
W=180;H=190;[f,c]=figure_start('F17_modal_paths',W,H);set(f,'DefaultAxesFontSize',9,'DefaultTextFontSize',9);ink=[.09 .14 .18];cols=[0 .447 .698;.835 .369 0;0 .50 .40;.47 .33 .56;.34 .70 .91;.45 .48 .50];
titles={'a  X3, 30 degrees','b  \Lambda, 30 degrees','c  X3, 60 degrees','d  \Lambda, 60 degrees'};topo=[1 4];angles=[30 60];
for d=1:2,for t=1:2
 p=(d-1)*2+t;bottoms=[.72 .42];heights=[.18 .20];ax=axes(f,'Position',[.11+(t-1)*.49 bottoms(d) .34 heights(d)]);hold(ax,'on');A=T(T.CaseID==sprintf('C005_T%d',topo(t))&T.AngleDeg==angles(d),:);
 for l=1:6,q=A(A.DiscreteCorrespondenceLabel==l,:);q=sortrows(q,'PathIndex');semilogx(ax,q.K3_kNm,q.Factor,'-','Color',cols(l,:),'LineWidth',.9);end
 q=A(A.OrderedRank==1,:);q=sortrows(q,'PathIndex');semilogx(ax,q.K3_kNm,q.Factor,'o','Color',ink,'MarkerFaceColor','w','MarkerSize',3.5,'LineStyle','none');
 set(ax,'XScale','log');xlim(ax,[250 1e5]);xticks(ax,[250 2500 1e5]);xticklabels(ax,{'250','2500','10^5'});ylabel(ax,'Positive eigenvalue, \lambda');style(ax);text(c,3+(t-1)*89,184-(d-1)*61,titles{p},'FontWeight','bold','FontSize',10,'Color',ink);
end,end
for l=1:6,x=14+(l-1)*26;plot(c,[x x+8],[176 176],'-','Color',cols(l,:),'LineWidth',1.3);text(c,x+10,176,sprintf('%d',l),'FontSize',9);end
text(c,3,68,'a to d horizontal axes: k_3 (kN m/rad). Colours show discrete labels and circles mark the first eigenvalue.','FontSize',9,'Color',[.4 .4 .4]);
text(c,3,59,'e  First mode identity across adjacent states','FontWeight','bold','FontSize',10,'Color',ink);text(c,92,59,'f  Polarization of the critical mode','FontWeight','bold','FontSize',10,'Color',ink);
ax=axes(f,'Position',[.11 .11 .34 .17]);hold(ax,'on');for d=1:2,for t=1:2,q=C(C.CaseID==sprintf('C005_T%d',topo(t))&C.AngleDeg==angles(d),:);mk='o';if t==2,mk='^';end;fill=cols(t,:);if d==2,fill='w';end;plot(ax,q.AdjacentFirstToFirstMAC,q.MatchedCriticalModeMAC,mk,'Color',cols(t,:),'MarkerFaceColor',fill,'MarkerSize',4,'LineStyle','none');end,end
plot(ax,[0 1],[0 1],':','Color',[.6 .6 .6]);xlim(ax,[0 1.03]);ylim(ax,[.92 1.005]);xlabel(ax,'L^2 MAC of adjacent first modes');ylabel(ax,'Matched L^2 MAC');style(ax);
ax=axes(f,'Position',[.60 .11 .34 .17]);hold(ax,'on');for d=1:2,for t=1:2,q=T(T.CaseID==sprintf('C005_T%d',topo(t))&T.AngleDeg==angles(d)&T.OrderedRank==1,:);q=sortrows(q,'PathIndex');ls='-';if d==2,ls='--';end;semilogx(ax,q.K3_kNm,100*q.GlobalM2BendingFraction,ls,'Color',cols(t,:),'LineWidth',1.2);end,end
set(ax,'XScale','log');xlim(ax,[250 1e5]);xticks(ax,[250 2500 1e5]);xticklabels(ax,{'250','2500','10^5'});ylim(ax,[0 102]);xlabel(ax,'k_3 (kN m/rad)');ylabel(ax,'Material M2 energy (%)');style(ax);
text(c,3,9,'e and f: X3 blue / \Lambda orange. Filled or solid: 30 degrees. Open or dashed: 60 degrees.','FontSize',9,'Color',[.4 .4 .4]);
text(c,3,4,'C005 fixed sections with P_0 and k_2 = 2500 kN m/rad fixed. A common displacement L^2 metric is used.','FontSize',9,'Color',[.4 .4 .4]);
study_export_figure(f,stage,'F17_modal_paths','F17_modal_paths',[W H],'Fresh generalized Hermite Ritz eigenspectra; 4 paths x13 stiffness states x6 modes; one common physical L2 metric, discrete six-mode correspondence.');
end
function style(ax),ax.Box='off';ax.TickDir='out';ax.LineWidth=.65;ax.YGrid='on';ax.GridAlpha=.15;ax.Layer='top';ax.FontName='Times New Roman';ax.FontSize=9;end
