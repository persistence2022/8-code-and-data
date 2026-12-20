function build_figure20_fatigue_sampling
stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));stem='F20_fatigue_sampling';d=fullfile(stage,'figures',stem,'data');
S=readtable(fullfile(d,'sampling_four_state_plotdata.csv'),'TextType','string');M=readtable(fullfile(d,'sampling_member_changes.csv'),'TextType','string');
Q=readtable(fullfile(d,'global_damage_plotdata.csv'),'TextType','string');assert(height(Q)==144&&all(Q.EnvelopeAccepted));
assert(height(S)==4&&all(S.BaselineGlobalDamage==S.RefinedGlobalDamage));
W=180;H=148;[f,c]=figure_start(stem,W,H);set(f,'DefaultAxesFontSize',9,'DefaultTextFontSize',9);
B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];gray=[.42 .46 .49];names={'X3 O','X3 F','\Lambda O','\Lambda F'};
lab(3,144,'a  Nested sampling of material points',10,'bold');lab(96,144,'b  Global changes across 144 states',10,'bold');
ax=axes(f,'Position',[.10 .635 .36 .275]);hold(ax,'on');
[s,p]=ndgrid(0:.125:1,0:7.5:352.5);base=(mod(round(s*8),2)==0)&(mod(round(p/7.5),2)==0);
scatter(ax,s(~base),p(~base),3,O,'filled');scatter(ax,s(base),p(base),10,B,'o');
xlim(ax,[-.05 1.05]);ylim(ax,[-10 360]);xticks(ax,[0 .5 1]);yticks(ax,[0 90 180 270 360]);xlabel(ax,'Station fraction, x/L','FontSize',9);ylabel(ax,'Fibre angle (deg)','FontSize',9);style(ax);
lab(3,82,'24 x 5 baseline + added sites = 48 x 9',9,'normal');
ax=axes(f,'Position',[.625 .635 .34 .26]);hold(ax,'on');
colors=[gray;G;.467 .333 .557];sc=["original","isotropic2500","isotropic25000"];marks={'o','+','^'};hh=gobjects(3,1);
for j=1:3
 a=Q(Q.Scenario==sc(j),:);hh(j)=plot(ax,a.ScenarioRecord,a.GlobalDamageIncrease_pct,marks{j},'Color',colors(j,:),'MarkerSize',3.5,'LineWidth',.8);
end
xlim(ax,[-2 146]);ylim(ax,[-.012 .23]);xticks(ax,[0 48 96 144]);yticks(ax,[0 .1 .2]);
xlabel(ax,'Scenario record (48 designs x 3)','FontSize',9);ylabel(ax,'Global damage increase (%)','FontSize',9);style(ax);ax.YGrid='on';
for j=1:3
 lx=[100 129 153];plot(c,lx(j),137,marks{j},'Color',colors(j,:),'MarkerSize',4,'LineWidth',.8);
 labels={'Original','2500','25000'};lab(lx(j)+3,137,labels{j},9,'normal');
end
text(ax,5,.214,sprintf('Max %.3f%%',max(Q.GlobalDamageIncrease_pct)),'FontSize',9);
lab(96,82,'10 changed and 144/144 envelopes accepted.',9,'normal');
lab(3,74,'c  Noncontrolling member changes',10,'bold');lab(96,74,'d  Fibre shifts at largest increases',10,'bold');
ax=axes(f,'Position',[.10 .17 .36 .275]);hold(ax,'on');h=gobjects(4,1);
for j=1:4
 a=M(M.CaseID==S.CaseID(j)&M.ConnectionIndex==S.ConnectionIndex(j)&M.MaterialPointGrid=="joint-refined",:);
 col=B;if j>=3,col=O;end;mk='o';if mod(j,2)==0,mk='+';end
 h(j)=plot(ax,a.MemberIndex,a.DeltaDamage,mk,'Color',col,'MarkerSize',3.2,'LineWidth',.7);
end
xlim(ax,[0 200]);ylim(ax,[-.0001 .0033]);xticks(ax,[0 100 200]);yticks(ax,[0 .001 .002 .003]);ax.YAxis.Exponent=-3;
xlabel(ax,'Member index within each topology','FontSize',9);ylabel(ax,'Increase in Miner damage, \DeltaD','FontSize',9);style(ax);ax.YGrid='on';
legend(ax,h,names,'NumColumns',2,'Location','northeast','Box','off','FontSize',9);
lab(96,63,'State',9,'bold');lab(112,63,'Member',9,'bold');lab(131,63,'Fibre: old/new',9,'bold');lab(165,63,'\DeltaD',9,'bold');
plot(c,[96 177],[59 59],'-','Color',[.75 .78 .8]);
for j=1:4
 y=53-(j-1)*9;
 lab(96,y,names{j},9,'normal');lab(114,y,sprintf('%d',S.MaxDeltaMember(j)),9,'normal');
 lab(132,y,sprintf('%g/%g',S.BaselineFibre_deg(j),S.RefinedFibre_deg(j)),9,'normal');
 lab(158,y,sprintf('%.2e',S.MaximumDeltaDamage(j)),9,'normal');
end
lab(96,16,'Changes occur at end I. Global controls stay fixed.',9,'normal');
lab(3,5,'Panels c and d: D01 N06. O: (0, \infty), F: (2500, 2500) kN m/rad. Fixed 0.5 deg load grid.',9,'normal');
drawnow;print(f,fullfile(stage,'figures',stem,[stem '.pdf']),'-dpdf','-painters');
study_export_figure(f,stage,stem,stem,[W H],'48 fixed common witnesses across three connections (144 envelopes), plus 16 nested grid development envelopes for the mechanism analysis.');
 function lab(x,y,t,sz,w),figure_label(c,x,y,t,sz,w);end
end
function style(ax)
ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=9;ax.GridAlpha=.25;ax.GridColor=[.7 .74 .78];ax.Layer='top';
end
