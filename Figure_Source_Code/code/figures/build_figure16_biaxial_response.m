function build_figure16_biaxial_response
stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));T=readtable(fullfile(stage,'figures','F16_biaxial_response','data','primary_states.csv'),'TextType','string');
W=180;H=164;[f,c]=figure_start('F16_biaxial_response',W,H);set(f,'DefaultAxesFontSize',9,'DefaultTextFontSize',9);ink=[.09 .14 .18];B=[0 .447 .698];O=[.835 .369 0];
k=[250 1000 2500 10000 100000];[X,Y]=meshgrid(log10(k),log10(k));Z=cell(2,2);
for d=1:2
 for t=1:2
  topo=[1 4];angles=[30 60];A=T(T.CaseID==sprintf('C005_T%d',topo(t))&T.AngleDeg==angles(d)&T.ForceField=="own",:);
  Z{t,d}=zeros(5);for i=1:5,for j=1:5,q=A.K2_kNm==k(j)&A.K3_kNm==k(i);assert(sum(q)==1);Z{t,d}(i,j)=A.ExactLowerFactor(q);end,end
 end
end
for t=1:2
 ax=axes(f,'Position',[.07+(t-1)*.49 .56 .39 .35]);hold(ax,'on');col=B;if t==2,col=O;end
 surf(ax,X,Y,Z{t,1},'FaceColor',.80+.20*col,'EdgeColor',col,'LineWidth',.75,'FaceAlpha',1);plot3(ax,X(:),Y(:),Z{t,1}(:),'o','Color',col,'MarkerFaceColor',col,'MarkerSize',3);
 view(ax,[-45 28]);ax.Box='off';ax.GridAlpha=.15;grid(ax,'on');ax.FontSize=9;ax.FontName='Times New Roman';xticks(ax,log10(k([1 3 5])));yticks(ax,log10(k([1 3 5])));xticklabels(ax,{'250','2500','10^5'});yticklabels(ax,{'250','2500','10^5'});zlim(ax,[0 ceil(max([Z{1,1}(:);Z{2,1}(:)]))]);xlabel(ax,'k_2 (kN m/rad)');ylabel(ax,'k_3 (kN m/rad)');zlabel(ax,'Critical factor, \lambda');
 names={'a  X3: two independent restraints','b  \Lambda: two independent restraints'};text(c,3+(t-1)*89,H-5,names{t},'FontSize',10,'FontWeight','bold','Color',ink);
end
text(c,3,83,'LC3 at 30 degrees. Markers give exact beam column evaluations and facets connect sampled states.','FontSize',9,'Color',[.4 .4 .4]);
ratios={Z{1,1}./Z{2,1},Z{1,2}./Z{2,2}};span=max(abs([ratios{1}(:);ratios{2}(:)]-1));
for d=1:2
 ax=axes(f,'Position',[.13+(d-1)*.49 .12 .32 .29]);hold(ax,'on');R=ratios{d};
 for i=1:5,for j=1:5
  v=(R(i,j)-1)/span;if v<0,col=(1+v)*[1 1 1]-v*B;else,col=(1-v)*[1 1 1]+v*O;end
  edge='none';lw=.5;if R(i,j)>1,edge=ink;lw=1;end
  patch(ax,j+[-.47 .47 .47 -.47],i+[-.47 -.47 .47 .47],col,'EdgeColor',edge,'LineWidth',lw);tc=ink;if abs(v)>.62,tc=[1 1 1];end
  text(ax,j,i,sprintf('%.3f',R(i,j)),'HorizontalAlignment','center','FontSize',9,'Color',tc);
 end,end
 axis(ax,[.5 5.5 .5 5.5]);xticks(ax,1:5);yticks(ax,1:5);xticklabels(ax,{'250','1k','2.5k','10k','100k'});yticklabels(ax,{'250','1k','2.5k','10k','100k'});xlabel(ax,'k_2 (kN m/rad)');ylabel(ax,'k_3 (kN m/rad)');ax.FontName='Times New Roman';ax.FontSize=9;ax.TickDir='out';ax.Box='off';
 names={'c  Relative factor at 30 degrees','d  Relative factor at 60 degrees'};text(c,3+(d-1)*89,76,names{d},'FontSize',10,'FontWeight','bold','Color',ink);
end
text(c,3,4,'Cells: \lambda_{X3}/\lambda_{\Lambda}. Blue < 1. Orange and black frames > 1. Each topology has fixed sections.','FontSize',9,'Color',[.4 .4 .4]);
study_export_figure(f,stage,'F16_biaxial_response','F16_biaxial_response',[W H],'Fresh 100 own-force C005 states from 200-state own/P0 paired grid; fixed-section factors and sampled spring coordinates.');
end
