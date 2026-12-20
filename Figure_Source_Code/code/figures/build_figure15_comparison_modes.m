function build_figure15_comparison_modes
stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));data=fullfile(stage,'figures','F15_comparison_modes','data');T=readtable(fullfile(data,'comparison_modes.csv'),'TextType','string');
W=180;H=158;cols={[.64 .67 .69],[0 .498 .4],[.46 .32 .60]};ink=[.09 .14 .18];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 H/10],'PaperUnits','centimeters','PaperPosition',[0 0 W/10 H/10],'PaperSize',[W/10 H/10],'Renderer','painters');set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5);
c=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],'Visible','off');hold(c,'on');text(c,3,154,'a  Modes of comparison fields for the same X3 design','FontSize',10,'FontWeight','bold','Color',ink);
ks=[0 2500 25000];titles={'Original restraint','Isotropic 2500','Isotropic 25000'};
for j=1:3
 name=sprintf('D01_N06_T1_k%d',ks(j));A=readtable(fullfile(data,[name '_mode_samples.csv']));E=readtable(fullfile(data,[name '_member_energy.csv']));ax=axes(f,'Position',[.025+(j-1)*.325 .46 .30 .43]);hold(ax,'on');
 for element=unique(A.NumericalElement).'
  a=A(A.NumericalElement==element,:);id=a.PhysicalMember(1);energy=E.BendingEnergyFraction(E.MemberID==id);value=max(0,min(1,(log10(max(energy,1e-7))+7)/6));col=(1-value)*[.76 .82 .85]+value*[.83 .28 .02];
  plot3(ax,a.X_mm/1000,a.Y_mm/1000,a.Z_mm/1000,'-','Color',[.83 .85 .86],'LineWidth',.35);
  plot3(ax,a.X_mm/1000+3*a.ModeX,a.Y_mm/1000+3*a.ModeY,a.Z_mm/1000+3*a.ModeZ,'-','Color',col,'LineWidth',.5+value*.7);
 end
 axis(ax,'equal');axis(ax,'off');view(ax,25,13);title(ax,titles{j},'FontSize',9,'FontWeight','bold','Color',cols{j});
 row=T(T.Topology==1&T.K2_kNm_rad==ks(j),:);text(c,5+(j-1)*59,71,sprintf('Box factor %.4f with top 5 energy %.1f%%',row.BoxLowerFactor,100*row.Top5BendingFraction),'FontSize',8,'Color',ink);
end
text(c,3,65,'Gray: original geometry. Coloured modes are scaled to 3 m. Darker lines carry greater material bending energy.','FontSize',8,'Color',[.4 .4 .4]);
text(c,3,56,'b  Spatial concentration of material bending energy','FontSize',10,'FontWeight','bold','Color',ink);text(c,99,56,'c  Bending polarization','FontSize',10,'FontWeight','bold','Color',ink);
ax=axes(f,'Position',[.10 .12 .38 .19]);hold(ax,'on');for i=1:height(T),k=find(ks==T.K2_kNm_rad(i));e=readtable(fullfile(data,sprintf('%s_k%d_member_energy.csv',T.CaseID(i),T.K2_kNm_rad(i))));v=sort(e.BendingEnergyFraction,'descend');ls='-';if T.Topology(i)==4,ls='--';end;plot(ax,1:numel(v),100*cumsum(v),ls,'Color',cols{k},'LineWidth',1);end
xlim(ax,[1 25]);ylim(ax,[0 102]);xticks(ax,[1 5 10 15 20 25]);xlabel(ax,'Members ranked by bending energy');ylabel(ax,'Cumulative energy (%)');style(ax);xline(ax,5,':','Color',[.5 .5 .5]);
text(c,7,8,'Solid: X3. Dashed: \Lambda. Gray, green and purple identify the three restraint scenarios.','FontSize',8,'Color',[.4 .4 .4]);
ax=axes(f,'Position',[.65 .12 .30 .19]);hold(ax,'on');v=[T.M2BendingFraction 1-T.M2BendingFraction]*100;b=barh(ax,1:height(T),v,.65,'stacked');b(1).FaceColor=[0 .447 .698];b(2).FaceColor=[.835 .369 0];b(1).EdgeColor='none';b(2).EdgeColor='none';ax.YDir='reverse';yticks(ax,1:6);yticklabels(ax,{'X3 original','X3 2500','X3 25000','\Lambda original','\Lambda 2500','\Lambda 25000'});xlim(ax,[0 100]);xlabel(ax,'Material bending energy (%)');style(ax);legend(ax,{'M2','M3'},'Position',[.79 .33 .17 .03],'Orientation','horizontal','Box','off','FontSize',8);
study_export_figure(f,stage,'F15_comparison_modes','F15_comparison_modes',[W H],'Six freshly computed full-circle comparison-field modes on two fixed D01 N06 designs. Shapes represent numerical comparison operators; colour encodes positive material bending-energy localization.');
end
function style(ax),ax.Box='off';ax.TickDir='out';ax.LineWidth=.65;ax.YGrid='on';ax.GridAlpha=.15;ax.Layer='top';end
