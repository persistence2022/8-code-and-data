function build_figure19_efficiency
stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));stem='F19_efficiency';d=fullfile(stage,'figures',stem,'data');
P=readtable(fullfile(d,'profile_functions.csv'),'TextType','string');T=readtable(fullfile(d,'paired_timings.csv'),'TextType','string');
S=readtable(fullfile(d,'timing_summary.csv'),'TextType','string');K=readtable(fullfile(d,'fatigue_kernel_checks.csv'),'TextType','string');
E=readtable(fullfile(d,'envelope_equivalence.csv'),'TextType','string');
assert(height(T)==12&&all(K.Pass));
W=180;H=148;[f,c]=figure_start(stem,W,H);set(f,'DefaultAxesFontSize',9,'DefaultTextFontSize',9);
B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];gray=[.42 .46 .49];
lab(3,144,'a  Measured inclusive profile',10,'bold');lab(96,144,'b  Fresh paired envelope timings',10,'bold');
ax=axes(f,'Position',[.20 .635 .27 .275]);hold(ax,'on');
names=["core_connection_envelope","beam_fatigue_envelope","lt_fatigue_damage_range_only","lt_read_markov"];
v=arrayfun(@(j)P.TotalSeconds(P.Function==names(j)),1:4);
barh(ax,1:4,v,.55,'FaceColor',B,'EdgeColor','none');set(ax,'YDir','reverse','YTick',1:4,'YTickLabel',{'Envelope','Fatigue','Range kernel','Input read'});
for j=1:4,text(ax,v(j)+.12,j,sprintf('%.2f',v(j)),'FontSize',9,'VerticalAlignment','middle');end
xlim(ax,[0 8]);xlabel(ax,'Inclusive time (s)','FontSize',9);style(ax);ax.XGrid='on';
lab(3,82,'Nested times include cold input reading.',9,'normal');
ax=axes(f,'Position',[.625 .635 .34 .275]);hold(ax,'on');
for ci=1:2
 col=B;if ci==2,col=O;end
 for rr=1:3
  a=T(T.CaseID==S.CaseID(ci)&T.Repetition==rr,:);
  old=a.Seconds(a.Implementation=="reference");new=a.Seconds(a.Implementation=="exact-partition");
  x=[1 2]+2*(ci-1)+(.09*(rr-2));plot(ax,x,[old new],'-o','Color',col,'MarkerFaceColor','w','MarkerSize',3.5,'LineWidth',.75);
 end
 plot(ax,[1 2]+2*(ci-1),[S.OriginalMedianSeconds(ci) S.NewMedianSeconds(ci)],'_','Color',col,'MarkerSize',12,'LineWidth',1.5);
 text(ax,1.5+2*(ci-1),5.3,sprintf('%.2fx',S.MedianSpeedup(ci)),'HorizontalAlignment','center','FontSize',9,'Color',col);
end
xlim(ax,[.6 4.4]);ylim(ax,[0 5.65]);xticks(ax,1:4);xticklabels(ax,{'Old','New','Old','New'});ylabel(ax,'Elapsed time (s)','FontSize',9);style(ax);ax.YGrid='on';
lab(119,82,'X3',9,'normal');lab(157,82,'\Lambda',9,'normal');
lab(3,74,'c  Exact replacement using knee partitions',10,'bold');lab(96,74,'d  Numerical agreement and scope',10,'bold');
patch(c,[3 88 88 3],[14 14 68 68],[.95 .97 .98],'EdgeColor','none');
lab(6,62,'1  Aggregate identical positive ranges',9,'normal');
lab(6,52,'2  Compiled bin gives candidate q',9,'normal');
lab(6,42,'3  Enforce u_q x < k \leq u_{q+1} x',9,'normal');
lab(6,32,'4  Retain prefix/suffix damage sums',9,'normal');
lab(6,22,'Correct using original products and retain fallback',9,'normal');
lab(96,63,'Comparison',9,'bold');lab(139,63,'Values',9,'bold');lab(156,63,'Max error',9,'bold');
plot(c,[96 177],[59 59],'-','Color',[.75 .78 .8]);
lab(96,53,'Old / new kernel',9,'normal');lab(139,53,'4890',9,'normal');lab(159,53,'0',9,'normal');
lab(96,43,'Direct sum over bins',9,'normal');lab(139,43,'4890',9,'normal');lab(156,43,'1.64e-15',9,'normal');
lab(96,33,'Envelope fields',9,'normal');lab(139,33,'1512',9,'normal');lab(159,33,'0',9,'normal');
lab(96,21,'12 paired states evaluated in 24 fresh envelopes.',9,'normal');
lab(3,5,'Elapsed times cover complete envelope evaluation for selected fixed designs.',9,'normal');
assert(height(E)==12&&all(E.Pass)&&all(E.SameDecision)&&max(E.MaximumScaledDifference)<1e-12);drawnow;print(f,fullfile(stage,'figures',stem,[stem '.pdf']),'-dpdf','-painters');
study_export_figure(f,stage,stem,stem,[W H],'exact fatigue partition; actual profile, paired elapsed calls, kernel and complete-envelope equivalence.');
 function lab(x,y,t,sz,w),figure_label(c,x,y,t,sz,w);end
end
function style(ax)
ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=9;ax.GridAlpha=.25;ax.GridColor=[.7 .74 .78];ax.Layer='top';
end
