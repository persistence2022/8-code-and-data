function build_figure02_geometry

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
out=fullfile(stage,'figures','F02_geometry_coverage');data=fullfile(out,'data');
M=readtable(fullfile(data,'geometry_members_angles.csv'),'TextType','string');
T=readtable(fullfile(data,'geometry_certificate_coverage.csv'),'TextType','string');
assert(height(T)==40);assert(sum(T.X3InPrior40to50)==7);assert(sum(T.LambdaInPrior40to50)==0);
assert(sum(T.Cert1pct_ug08)==15);assert(sum(T.Cert1pct_ug1)==6);
W=180;H=139;B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];ink=[.09 .14 .18];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 H/10],...
 'PaperUnits','centimeters','PaperPosition',[0 0 W/10 H/10],'PaperSize',[W/10 H/10],...
 'Renderer','painters','Name','F02 Geometry and proof coverage','NumberTitle','off');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,...
 'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5);
canvas=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],'Visible','off');hold(canvas,'on');
label(3,135,'a  Actual paired geometry',10,'bold',ink);
label(89,135,'b  Original angular coverage',10,'bold',ink);
label(89,66,'c  Certificate coverage by panel count',10,'bold',ink);
label(3,128,'C006: D_b = 24 m, \eta = 0.5, N = 6',8.5,'normal',ink);
for j=1:2
    id=["C006_T1","C006_T4"];names={'X3','\Lambda'};cols={B,O};
    q=M(M.CaseID==id(j),:);ax=axes(f,'Position',[.025+(j-1)*.205 .24 .195 .62]);hold(ax,'on');
    for k=1:height(q)
        plot3(ax,[q.Xi(k),q.Xj(k)]/1000,[q.Yi(k),q.Yj(k)]/1000,[q.Zi(k),q.Zj(k)]/1000,...
          '-','Color',cols{j},'LineWidth',.65);
    end
    axis(ax,'equal');view(ax,25,16);xlim(ax,[-14 14]);ylim(ax,[-14 14]);zlim(ax,[0 84]);
    ax.XTick=[];ax.YTick=[];ax.ZTick=0:20:80;ax.Box='off';ax.XColor='none';ax.YColor='none';
    ax.ZColor=ink;ax.LineWidth=.65;ax.Projection='orthographic';
    axis(ax,'off');
    title(ax,names{j},'Color',cols{j},'FontSize',10,'FontWeight','bold');
end
r=T(T.FamilyID=="C006",:);
label(6,31,'Lattice height: 81.9 m',8.5,'normal',ink);
label(6,25,sprintf('X3:  \\theta_{face} = %.2f%s',r.X3FaceAngle_deg,char(176)),8.5,'normal',B);
label(6,19,sprintf('\\Lambda: \\theta_{face} = %.2f%s',r.LambdaFaceAngle_deg,char(176)),8.5,'normal',O);
label(6,12,'The same outer shape and N give unequal brace angles.',8,'normal',ink);

ax=axes(f,'Position',[.51 .565 .455 .335]);hold(ax,'on');
patch(ax,[.5 8.5 8.5 .5],[40 40 50 50],[.90 .96 .93],'EdgeColor','none');
p1=plot(ax,T.Nseg,T.X3FaceAngle_deg,'o','Color',B,'MarkerFaceColor',B,'MarkerSize',4,'LineStyle','none');
p2=plot(ax,T.Nseg,T.LambdaFaceAngle_deg,'^','Color',O,'MarkerFaceColor','w','MarkerSize',4.5,'LineStyle','none');
xlim(ax,[.5 8.5]);ylim(ax,[35 90]);xticks(ax,[1 2 3 4 5 6 8]);yticks(ax,[40 50 60 70 80 90]);
xlabel(ax,'Panel count, N','FontSize',9);ylabel(ax,'Angle projected on a face (deg)','FontSize',9);
styleax(ax);legend(ax,[p1 p2],{'X3','\Lambda'},'Location','northeast','Box','off','FontSize',8.5);
text(ax,.75,44.3,'Reference band from 40 to 50 deg','FontSize',8,'Color',G);

ax=axes(f,'Position',[.51 .155 .455 .255]);hold(ax,'on');
ns=unique(T.Nseg)';cnt=zeros(numel(ns),2);nt=zeros(numel(ns),1);
for j=1:numel(ns)
 ix=T.Nseg==ns(j);nt(j)=sum(ix);cnt(j,:)=[sum(T.Cert1pct_ug08(ix)),sum(T.Cert1pct_ug1(ix))];
end
b=bar(ax,1:numel(ns),cnt,.72,'grouped');b(1).FaceColor=G;b(2).FaceColor=[.52 .56 .59];
b(1).EdgeColor='none';b(2).EdgeColor='none';
xticks(ax,1:numel(ns));xticklabels(ax,string(ns));xlim(ax,[.4 numel(ns)+.6]);ylim(ax,[0 9]);yticks(ax,0:2:8);
xlabel(ax,'Panel count, N','FontSize',9);ylabel(ax,'1% certificates (count)','FontSize',9);styleax(ax);
for j=1:numel(ns)
    text(ax,j,8.2,sprintf('n=%d',nt(j)),'HorizontalAlignment','center','FontSize',8,'Color',ink);
    if cnt(j,1)==0,text(ax,j,0.5,'0 / 0','HorizontalAlignment','center','FontSize',8,'Color',[.4 .4 .4]);end
end
plot(canvas,[94 101],[60.8 60.8],'-','Color',G,'LineWidth',3);
label(103,60.8,'u_g = 0.8',8.5,'normal',ink);
plot(canvas,[133 140],[60.8 60.8],'-','Color',[.52 .56 .59],'LineWidth',3);
label(142,60.8,'u_g = 1.0',8.5,'normal',ink);
label(89,10,'X3 reference band: 7 families, 0 certificates.',8.5,'bold',G);
label(3,3.5,'40 paired geometries. The shaded band follows prior guidance on brace angles.',8,'normal',[.4 .4 .4]);

savefig(f,fullfile(out,'F02_geometry_coverage.fig'));
exportgraphics(f,fullfile(out,'F02_geometry_coverage_matlab_vector.pdf'),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(out,'F02_geometry_coverage.svg'),'-dsvg','-painters');
print(f,fullfile(out,'F02_geometry_coverage_preview.png'),'-dpng','-r180');
texts=findall(f,'Type','text');fs=arrayfun(@(h)get(h,'FontSize'),texts);fs=fs(fs>0);
receipt=struct('MATLAB',version,'FigureID','F02','FinalSize_mm',[W H],...
 'NativeGraphicsObjects',numel(findall(f)),'TextObjects',numel(texts));
receipt.PatchObjects=numel(findall(f,'Type','patch'));receipt.LineObjects=numel(findall(f,'Type','line'));
receipt.ImageObjects=numel(findall(f,'Type','image'));receipt.MinFont_pt=min(fs);
receipt.ScientificData='Inherited study geometry reconstruction and finite-domain certificate coverage; no fresh study scientific calculations.';
receipt.Summary=struct('Families',40,'X3InBand',7,'LambdaInBand',0,'Certificates08',15,'Certificates10',6);
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',receipt.FinalSize_mm),PrettyPrint=true));fclose(fid);
close(f);f=openfig(fullfile(out,'F02_geometry_coverage.fig'),'invisible');assert(isempty(findall(f,'Type','image')));close(f);
disp(receipt);
    function label(x,y,s,sz,wt,col)
      text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,...
       'Color',col,'Interpreter','tex','VerticalAlignment','middle');
    end
end
function styleax(ax)
 ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=8.5;
 ax.XGrid='off';ax.YGrid='on';ax.GridColor=[.75 .78 .8];ax.GridAlpha=.3;ax.Layer='top';
end
