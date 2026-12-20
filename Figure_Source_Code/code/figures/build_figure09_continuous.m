function build_figure09_continuous(stageRoot)


if nargin<1,stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end

out=fullfile(stageRoot,'figures','F09_continuous_direction');data=fullfile(out,'data');
guard=jsondecode(fileread(fullfile(data,'frozen_plot_inputs.json')));
for j=1:numel(guard.Files),assert(strcmp(local_file_hash(fullfile(data,guard.Files(j).Path)),guard.Files(j).SHA256),'Figure9:InputBytesChanged','Frozen figure data changed.');end
T=readtable(fullfile(data,'box_mesh_factors.csv'));A=readtable(fullfile(data,'force_envelopes.csv'));meta=jsondecode(fileread(fullfile(data,'scope.json')));
stored=load(fullfile(data,'D01_N06_T1_n4.mat'),'H');H=stored.H;e=meta.Subsegment;li=meta.LoadRow;fresh=0;
angles=A.Angle_deg;p1=A.EndI_N;p2=A.EndJ_N;actual=A.AllRowsEndpointMaximum_N;sector=A.TenDegreeSectorUpper_N;P=zeros(e,1);P(e)=A.FullCircleUpper_N(1);
B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];grey=[.4 .4 .4];W=180;HH=150;
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 HH/10],'PaperUnits','centimeters','PaperPosition',[0 0 W/10 HH/10],'PaperSize',[W/10 HH/10],'Renderer','painters');set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',8.5,'DefaultTextFontSize',8.5);
c=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 HH],'Visible','off');hold(c,'on');label(3,146,'a  Harmonic end compression');label(94,146,'b  Sector bounds over all load rows');label(3,76,'c  Comparison factor over continuous directions');label(94,76,'d  Computational cost of the comparison');
ax=axes(f,'Position',[.09 .62 .365 .28]);hold(ax,'on');plot(ax,angles,p1/1e6,'Color',B,'LineWidth',1);plot(ax,angles,p2/1e6,'--','Color',O,'LineWidth',1);for j=1:numel(H.AuditAngles_deg),plot(ax,H.AuditAngles_deg(j),H.EndpointForces_N(e,1,li,j)/1e6,'o','Color',B,'MarkerFaceColor','w','MarkerSize',3);end
xlabel(ax,'Wind direction (deg)');ylabel(ax,'Compression (MN)');xlim(ax,[0 360]);xticks(ax,0:90:360);legend(ax,{'End I','End J','Direct recovery'},'Location','best','Box','off','FontSize',8);style(ax);
text(c,3,138,sprintf('D01 N06 X3, numerical segment %d under load row %d.',e,li),'FontSize',8,'Color',grey);
ax=axes(f,'Position',[.59 .62 .365 .28]);hold(ax,'on');plot(ax,angles,actual/1e6,'Color',B,'LineWidth',1);plot(ax,angles,sector/1e6,'Color',O,'LineWidth',.9);plot(ax,[0 360],[P(e) P(e)]/1e6,'--','Color',grey,'LineWidth',.8);xlim(ax,[0 360]);xticks(ax,0:90:360);xlabel(ax,'Wind direction (deg)');ylabel(ax,'Compression (MN)');legend(ax,{'Actual maximum','10 deg sector bound','Full circle bound'},'Position',[.62 .73 .27 .12],'Box','off','FontSize',8);style(ax);
ax=axes(f,'Position',[.09 .16 .365 .27]);hold(ax,'on');cols={B,O};marks={'o','^'};
for ti=1:2,tt=[1 4];q=T(T.Topology==tt(ti),:);plot(ax,q.Segments,q.BoxStableLower,['-' marks{ti}],'Color',cols{ti},'MarkerFaceColor','w','LineWidth',1,'MarkerSize',4);end
yline(ax,1,':','Color',grey,'HandleVisibility','off');xticks(ax,[1 2 4 8]);xlim(ax,[.5 8.5]);xlabel(ax,'Subsegments per physical member');ylabel(ax,'Lower bound on positive energy factor');legend(ax,{'X3','\Lambda'},'Location','best','Box','off');style(ax);
ax=axes(f,'Position',[.59 .16 .365 .27]);hold(ax,'on');for ti=1:2,tt=[1 4];q=T(T.Topology==tt(ti),:);plot(ax,q.Segments,q.HarmonicSeconds+q.BracketSeconds,['-' marks{ti}],'Color',cols{ti},'MarkerFaceColor','w','LineWidth',1,'MarkerSize',4);end
xticks(ax,[1 2 4 8]);xlim(ax,[.5 8.5]);xlabel(ax,'Subsegments per physical member');ylabel(ax,'Wall time (s)');legend(ax,{'X3','\Lambda'},'Location','best','Box','off');style(ax);
text(c,3,8,'For fixed development designs, the compression box covers all 16 load rows and all directions.','FontSize',8,'Color',grey);
stem='F09_continuous_direction';savefig(f,fullfile(out,[stem '.fig']));exportgraphics(f,fullfile(out,[stem '_matlab_vector.pdf']),'ContentType','vector','BackgroundColor','white');print(f,fullfile(out,[stem '.svg']),'-dsvg','-painters');print(f,fullfile(out,[stem '.emf']),'-dmeta','-painters');print(f,fullfile(out,[stem '_preview.png']),'-dpng','-r180');
texts=findall(f,'Type','text');r=struct('MATLAB',version,'FigureID','F09','FinalSize_mm',[W HH],'NativeGraphicsObjects',numel(findall(f)),'TextObjects',numel(texts),'ImageObjects',numel(findall(f,'Type','image')),'MinFont_pt',min(arrayfun(@(x)x.FontSize,texts)),'ComparisonCases',height(T),'FreshBracketComputationsThisInvocation',fresh,'ReusedBracketComputationsThisInvocation',height(T)-fresh);local_writejson(fullfile(out,'figure_parameters.json'),struct('FinalSize_mm',r.FinalSize_mm));close(f);f=openfig(fullfile(out,[stem '.fig']),'invisible');assert(isempty(findall(f,'Type','image')));close(f);disp(T);
 function label(x,y,t),text(c,x,y,t,'FontSize',10,'FontWeight','bold','Color',[.09 .14 .18]);end
end
function style(ax)
ax.Box='off';ax.TickDir='out';ax.LineWidth=.65;ax.YGrid='on';ax.GridColor=[.75 .78 .8];ax.GridAlpha=.3;ax.Layer='top';
end

function value=local_file_hash(path)
fid=fopen(path,'rb');assert(fid>=0);bytes=fread(fid,Inf,'*uint8');fclose(fid);
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function local_writejson(path,value)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);fprintf(fid,'%s',jsonencode(value,PrettyPrint=true));fclose(fid);
end
