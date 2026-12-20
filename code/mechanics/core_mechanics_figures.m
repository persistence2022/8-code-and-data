function core_mechanics_figures(~,out,S,~,~)
dest=fullfile(out,'figures');if ~isfolder(dest),mkdir(dest);end
colors=[.1 .35 .65;.8 .3 .15];ids=["C005_T1" "C005_T4"];names={'X3','Lambda'};
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 17 10]);ax=axes(f);hold(ax,'on');
for i=1:2
 for t=1:2
  tags=["own" "P0"];U=sortrows(S(S.CaseID==ids(i)&isinf(S.K3_kNm)&S.K2_kNm>0&isfinite(S.K2_kNm)&S.FieldTag==tags(t),:),'K2_kNm');style='-o';if t==2,style='--s';end
  semilogx(ax,U.K2_kNm,U.MinimumCriticalUpper,style,'Color',colors(i,:),'LineWidth',1.2,'MarkerSize',4,'DisplayName',sprintf('%s %s',names{i},tags(t)));
 end
end
set(ax,'XScale','log','FontName','Times New Roman','FontSize',10.5,'Box','on');grid(ax,'on');xlabel(ax,'Physical M2 spring stiffness (kN m/rad)','FontSize',9.9);ylabel(ax,'Minimum elastic factor over 12 sampled directions','FontSize',9.9);legend(ax,'Location','northwest','FontName','Times New Roman','FontSize',8.5);title(ax,'C005, fixed sections, LC3; M3 retains original rigid constraint','FontWeight','normal','FontSize',9.5);
export(f,'physical_M2_comparison',17,10);close(f);
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 17 10]);tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
for i=1:2
 ax=nexttile(tl);hold(ax,'on');
 for t=1:2
  k2=[2500 inf];U=sortrows(S(S.CaseID==ids(i)&S.K2_kNm==k2(t)&S.FieldTag=="own",:),'K3_kNm');
  plot(ax,1:height(U),U.MinimumCriticalUpper,'-o','Color',colors(t,:),'LineWidth',1.2,'MarkerSize',4,'DisplayName',sprintf('k2 = %g',k2(t)));
 end
 xticks(ax,1:3);xticklabels(ax,{'2500','25000','Inf'});set(ax,'FontName','Times New Roman','FontSize',10.5,'Box','on');grid(ax,'on');xlabel(ax,'Physical M3 spring (kN m/rad)','FontSize',9.9);ylabel(ax,'12-direction minimum elastic factor','FontSize',9.9);title(ax,names{i},'FontWeight','normal','FontSize',9.5);legend(ax,'Location','best','FontName','Times New Roman','FontSize',8.5);
end
export(f,'dual_axis_sensitivity',17,10);close(f);
 function export(fig,name,w,h)
  set(fig,'PaperUnits','centimeters','PaperSize',[w h],'PaperPosition',[0 0 w h],'Renderer','painters');savefig(fig,fullfile(dest,[name '.fig']));print(fig,fullfile(dest,[name '.pdf']),'-dpdf','-painters');print(fig,fullfile(dest,[name '.emf']),'-dmeta');print(fig,fullfile(dest,[name '.png']),'-dpng','-r180');
 end
end
