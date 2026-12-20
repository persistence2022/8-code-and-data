function build_figure12_search_cost
here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));stem='F12_search_and_qualification';out=fullfile(stage,'figures',stem);
S=readtable(fullfile(out,'data','start_comparison.csv'),'TextType','string');
C=readtable(fullfile(out,'data','qualification_costs.csv'),'TextType','string');
T=readtable(fullfile(out,'data','qualification_traces.csv'),'TextType','string');
R=jsondecode(fileread(fullfile(out,'data','search_timing.json')));
assert(height(S)==96&&height(C)==48&&all(C.SearchCalls==64));
W=180;H=181;[f,c]=figure_start(stem,W,H);B=[0 .447 .698];O=[.835 .369 0];gray=[.42 .46 .49];
figure_label(c,3,177,'a  Two starts at the same search budget',10,'bold');
figure_label(c,96,177,'b  The sole repaired start',10,'bold');
plot(c,10,168,'o','Color',B,'MarkerFaceColor',B,'MarkerSize',4);figure_label(c,14,168,'X3',8.5,'normal');
plot(c,33,168,'o','Color',O,'MarkerFaceColor',O,'MarkerSize',4);figure_label(c,37,168,'\Lambda',8.5,'normal');
figure_label(c,57,168,'Filled: D blocks. Open: V blocks.',8,'normal');
ax=axes(f,'Position',[.10 .60 .36 .29]);hold(ax,'on');ids=unique(S.CaseID,'stable');vals=zeros(48,2);
for j=1:48
 a=S(S.CaseID==ids(j),:);assert(height(a)==2);small=a(a.Start=="commonRoleSmall",:);mid=a(a.Start=="commonRoleMid",:);
 vals(j,:)=[small.ValidatedMass_kg mid.ValidatedMass_kg]/1000;col=B;if small.Topology==4,col=O;end
 fill=col;if small.Partition=="evaluation",fill='w';end
 plot(ax,vals(j,1),vals(j,2),'o','Color',col,'MarkerFaceColor',fill,'MarkerSize',4);
end
lo=floor(min(vals(:))/50)*50;hi=ceil(max(vals(:))/50)*50;plot(ax,[lo hi],[lo hi],':','Color',gray);xlim(ax,[lo hi]);ylim(ax,[lo hi]);
xlabel(ax,'Validated mass: small start (t)','FontSize',8.5);ylabel(ax,'Validated mass: mid start (t)','FontSize',8.5);figure_style(ax);ax.XGrid='on';ax.YGrid='on';
ax=axes(f,'Position',[.615 .60 .34 .29]);hold(ax,'on');
repaired=T(startsWith(T.Phase,'nominal-')&T.Repair>0,:);assert(height(repaired)==1);
initial=T(T.CaseID==repaired.CaseID&T.Phase==repaired.Phase&T.Repair==0,:);assert(height(initial)==1);
final=T(T.CaseID==repaired.CaseID&T.Phase=="common-final",:);assert(height(final)==3);
ratios=[initial.MaxConstraintRatio repaired.MaxConstraintRatio max(final.MaxConstraintRatio)];
plot(ax,1:3,ratios,'-o','Color',B,'MarkerFaceColor','w','MarkerSize',5,'LineWidth',1.1);
yline(ax,1+1e-6,'--','Color',gray);xlim(ax,[.7 3.3]);ylim(ax,[.985 1.004]);yticks(ax,[.985 .99 .995 1]);
xticks(ax,1:3);xticklabels(ax,{'Initial 1 deg','Repair 1 deg','Common 0.5 deg'});xtickangle(ax,0);
ylabel(ax,'Maximum acceptance ratio','FontSize',8.5);figure_style(ax);ax.YGrid='on';
text(ax,.83,1.0025,sprintf('%.6f > 1.000001',initial.MaxConstraintRatio),'FontSize',8,'Interpreter','none');
text(ax,1,ratios(1)-.0035,sprintf('%.3f t',initial.Mass_kg/1000),'FontSize',8,'HorizontalAlignment','center');
text(ax,2.5,.987,sprintf('%.3f t after repair',repaired.Mass_kg/1000),'FontSize',8,'HorizontalAlignment','center');
figure_label(c,3,96,'c  Recorded elapsed time per case',10,'bold');
figure_label(c,96,96,'d  Qualification accounting',10,'bold');
ax=axes(f,'Position',[.10 .19 .36 .27]);hold(ax,'on');
for j=1:48
 col=B;if C.Topology(j)==4,col=O;end
 fill=col;if C.Partition(j)=="evaluation",fill='w';end
 plot(ax,C.Nseg(j),C.ElapsedSeconds(j),'o','Color',col,'MarkerFaceColor',fill,'MarkerSize',4);
end
xlim(ax,[min(C.Nseg)-.3,max(C.Nseg)+.3]);xticks(ax,min(C.Nseg):max(C.Nseg));
xlabel(ax,'Panel count, N','FontSize',8.5);ylabel(ax,'Elapsed time per case (s)','FontSize',8.5);figure_style(ax);ax.YGrid='on';
nom=startsWith(T.Phase,'nominal-');first=nom&T.Repair==0;common=startsWith(T.Phase,'common-');
firstPass=sum(T.EnvelopePass(first));nomRepair=numel(unique(T.CaseID(nom&T.Repair>0)+"_"+T.Phase(nom&T.Repair>0)));
commonRepair=numel(unique(T.CaseID(common&T.Repair>0)));
facts={sprintf('Search: 96 starts x 32 calls = %d',sum(C.SearchCalls));...
 sprintf('First 1 deg pass: %d / 96 starts',firstPass);...
 sprintf('Nominal repaired starts: %d / 96',nomRepair);...
 sprintf('Common 0.5 deg qualified: %d / 48',sum(isfinite(C.Common_kg)));...
 sprintf('Further common repair: %d / 48 cases',commonRepair);...
 sprintf('Continuous box trials: %d',sum(C.BoxTrials));...
 sprintf('Envelopes on fine grids: %d',sum(C.ValidationCalls+C.QualificationCalls));...
 sprintf('Batch wall time: %.1f s (%d workers)',R.ElapsedSeconds,R.Workers)};
for j=1:numel(facts),figure_label(c,97,83-(j-1)*6.3,facts{j},8.5,'normal');end
figure_label(c,3,17,'Search and qualification run with four concurrent workers.',8,'normal',gray);
figure_label(c,3,9,'The 0.5 degree grid tests other acceptance criteria while the continuous box qualifies elastic stability.',8,'normal',gray);
figure_finish(f,out,stem,[W H],'bounded two-start search and executed candidate/common qualification accounting.');
end
