function build_figure03_certificates

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
out=fullfile(stage,'figures','F03_mass_certificates');data=fullfile(out,'data');
T=readtable(fullfile(data,'geometry_certificate_coverage.csv'),'TextType','string');
S=readtable(fullfile(data,'C002_staircase.csv'),'TextType','string');
E=readtable(fullfile(data,'C002_first_loss_groups.csv'),'TextType','string');
assert(height(T)==40);assert(sum(T.Cert1pct_ug08)==15);assert(sum(T.Cert1pct_ug1)==6);
assert(abs(E.GroupMassChange_kg(1)+8081.27162220879)<1e-6);
W=180;H=150;B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];ink=[.09 .14 .18];gray=[.5 .55 .58];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 H/10],...
 'PaperUnits','centimeters','PaperPosition',[0 0 W/10 H/10],'PaperSize',[W/10 H/10],...
 'Renderer','painters','Name','F03 Discrete certificate sensitivity','NumberTitle','off');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,...
 'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5);
canvas=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],'Visible','off');hold(canvas,'on');
label(3,146,'a  Certificate transitions caused by catalogue choices',10,'bold',ink);
label(3,76,'b  C002: a discrete transition in the lower bound',10,'bold',ink);
label(99,76,'c  Catalogue switch at the first loss',10,'bold',ink);
[v,ix]=sort(T.UpperContrast_ug08_percent);
w=T.UpperContrast_ug1_percent(ix);n=(1:height(T))';
ax=axes(f,'Position',[.09 .65 .865 .26]);hold(ax,'on');
patch(ax,[.5 40.5 40.5 .5],[-105 -105 -1 -1],[.92 .97 .94],'EdgeColor','none');
for k=1:numel(n)
    plot(ax,[n(k) n(k)],[v(k) w(k)],'-','Color',[.7 .73 .75],'LineWidth',.75);
end
p1=plot(ax,n,v,'o','Color',G,'MarkerFaceColor',G,'MarkerSize',4,'LineStyle','none');
p2=plot(ax,n,w,'s','Color',gray,'MarkerFaceColor','w','MarkerSize',4,'LineStyle','none');
yline(ax,-1,':','Color',ink,'LineWidth',.9);
xlim(ax,[.4 40.6]);ylim(ax,[-105 165]);xticks(ax,[1 5 10 15 20 25 30 35 40]);yticks(ax,[-100 -50 0 50 100 150]);
xlabel(ax,'Family rank by the original upper contrast bound','FontSize',9);
ylabel(ax,'Upper contrast bound (%)','FontSize',9);styleax(ax);
legend(ax,[p1 p2],{'u_g = 0.8','u_g = 1.0'},'Location','northwest','Box','off','FontSize',8.5,'AutoUpdate','off');
text(ax,23,-82,'Symmetric contrast certified below -1%', 'Color',G,'FontSize',8);
ic=find(T.FamilyID(ix)=="C002");
plot(ax,[ic ic],[v(ic) w(ic)],'-','Color',O,'LineWidth',1.5);
text(ax,ic+.7,w(ic)+11,'C002','Color',O,'FontSize',8.5);
label(3,82,'Fixed X3 witness with a varied relaxation of the necessary rule.',8.5,'normal',ink);

ax=axes(f,'Position',[.09 .16 .405 .28]);hold(ax,'on');
sel=S.u_g<=.81;xx=S.u_g(sel);yy=S.LambdaLower_kg(sel)/1000;
xx=[xx;.81];yy=[yy;yy(end)];
pl=plot(ax,xx,yy,'-','Color',O,'LineWidth',1.4);
pu=yline(ax,S.X3UpperGuarded_kg(1)/1000,'-','Color',B,'LineWidth',1.1);
event=E.EventParameter(1);xline(ax,event,':','Color',[.35 .35 .35],'LineWidth',.9);
xlim(ax,[.7996 .8104]);ylim(ax,[415 436]);xticks(ax,[.800 .805 .810]);yticks(ax,[420 425 430 435]);
xlabel(ax,'Acceptance parameter, u_g','FontSize',9);ylabel(ax,'Mass (t)','FontSize',9);styleax(ax);
legend(ax,[pl pu],{'L_{\Lambda}','Archived U_{X3}'},'Location','northeast','Box','off','FontSize',8.5);
text(ax,.8051,417.3,sprintf('u_g = %.7f',event),'FontSize',8,'Color',ink);
text(ax,.8002,433.9,'431.920 t','FontSize',8,'Color',O);

box(100,56,76,12,[.95 .97 .98]);
label(103,63,'Before event:  D = 1175, t = 24 mm',8.5,'normal',ink);
label(103,58,'After event:    D = 1150, t = 23 mm',8.5,'normal',ink);
label(100,49,'One group in the lower relaxation changes.',8.5,'normal',ink);
label(100,43,'\Delta L_{\Lambda} = -8.08127 t',9.5,'bold',O);
label(100,36,'Upper contrast:  -1.2504%  \rightarrow  +0.6598%',8.5,'normal',ink);
box(100,16,76,15,[.93 .97 .95]);
label(103,26,'The certificate is lost and ordering is unresolved.',8.5,'bold',G);
label(103,20,'The necessary bound switches with X3 fixed.',8,'normal',ink);
label(3,9,'Catalogue event locations follow the encoded acceptance predicates.',8,'normal',[.4 .4 .4]);
label(3,3.5,'Contrast: 200(U_{X3} - L_{\Lambda})/(U_{X3} + L_{\Lambda}). The witness retains its stated qualification.',8,'normal',[.4 .4 .4]);
savefig(f,fullfile(out,'F03_mass_certificates.fig'));
exportgraphics(f,fullfile(out,'F03_mass_certificates_matlab_vector.pdf'),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(out,'F03_mass_certificates.svg'),'-dsvg','-painters');
print(f,fullfile(out,'F03_mass_certificates_preview.png'),'-dpng','-r180');
texts=findall(f,'Type','text');fs=arrayfun(@(h)get(h,'FontSize'),texts);fs=fs(fs>0);
receipt=struct('MATLAB',version,'FigureID','F03','FinalSize_mm',[W H],...
 'NativeGraphicsObjects',numel(findall(f)),'TextObjects',numel(texts),...
 'PatchObjects',numel(findall(f,'Type','patch')),'LineObjects',numel(findall(f,'Type','line')),...
 'ImageObjects',numel(findall(f,'Type','image')),'MinFont_pt',min(fs));
receipt.ScientificData='Archived catalogue bound and transition data.';
receipt.Summary=struct('EventParameter',event,'LowerBoundMassChange_kg',E.GroupMassChange_kg(1));
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',receipt.FinalSize_mm),PrettyPrint=true));fclose(fid);
close(f);f=openfig(fullfile(out,'F03_mass_certificates.fig'),'invisible');assert(isempty(findall(f,'Type','image')));close(f);disp(receipt);
 function label(x,y,s,sz,wt,col)
 text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,'Color',col,'Interpreter','tex','VerticalAlignment','middle');
 end
 function box(x,y,w,h,c)
 patch(canvas,[x x+w x+w x],[y y y+h y+h],c,'EdgeColor','none');
 end
end
function styleax(ax)
 ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=8.5;
 ax.XGrid='off';ax.YGrid='on';ax.GridColor=[.75 .78 .8];ax.GridAlpha=.3;ax.Layer='top';
end
