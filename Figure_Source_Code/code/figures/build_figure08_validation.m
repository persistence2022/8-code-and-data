function build_figure08_validation

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
out=fullfile(stage,'figures','F08_independent_validation');data=fullfile(out,'data');
T=readtable(fullfile(data,'validation_summary_plotdata.csv'),'TextType','string');
assert(height(T)==52);assert(all(string(T.Pass)=="True"));
A0=jsondecode(fileread(fullfile(data,'mass_comparisons.json')));
assert(A0.Cases==48&&A0.Checks==2352&&A0.Contrasts==64&&A0.PanelChoices==32&&A0.MaximumScaledDifference<1e-12);
W=180;H=177;B=[0 .447 .698];O=[.835 .369 0];G=[0 .498 .4];P=[.467 .333 .557];ink=[.09 .14 .18];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W/10 H/10],...
 'PaperUnits','centimeters','PaperPosition',[0 0 W/10 H/10],'PaperSize',[W/10 H/10],...
 'Renderer','painters','Name','F08 Independent numerical validation','NumberTitle','off');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,...
 'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5);
canvas=axes(f,'Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],'Visible','off');hold(canvas,'on');
label(3,173,'a  Analytical beams with relative springs',10,'bold',ink);
label(94,173,'b  Independent Abaqus tower checks',10,'bold',ink);

ax=axes(f,'Position',[.10 .61 .34 .28]);hold(ax,'on');
q=T.Group=="Analytical relative-spring beam"&T.Unit=="relative";
A=T(q,:);v1=A.Value(A.Check=="displacement");v2=A.Value(A.Check=="end moment");
p1=semilogy(ax,1:4,v1,'o','Color',B,'MarkerFaceColor',B,'MarkerSize',4.5,'LineStyle','none');
p2=semilogy(ax,1:4,v2,'s','Color',O,'MarkerFaceColor','w','MarkerSize',4.5,'LineStyle','none');
yline(ax,1e-5,':','Limit 10^{-5}','FontName','Times New Roman','FontSize',8,'Color',[.4 .4 .4],'LabelHorizontalAlignment','left');
set(ax,'YScale','log');xlim(ax,[.5 4.5]);ylim(ax,[5e-9 3e-5]);xticks(ax,1:4);xticklabels(ax,{'A:k_2','A:k_3','B:k_2','B:k_3'});
yticks(ax,[1e-8 1e-7 1e-6 1e-5]);ylabel(ax,'Relative discrepancy','FontSize',9);styleax(ax);
legend(ax,[p1 p2],{'Displacement','End moment'},'Location','northeast','Box','off','FontSize',8,'AutoUpdate','off');

q=T.Group=="Independent Abaqus tower";
A=T(q,:);v1=A.Value(A.Check=="positive factor discrepancy");v2=A.Value(A.Check=="1 - translation MAC");
ax=axes(f,'Position',[.60 .61 .16 .28]);hold(ax,'on');
semilogy(ax,1:3,v1,'o','Color',B,'MarkerFaceColor',B,'MarkerSize',4.5,'LineStyle','none');
yline(ax,1e-3,':','Color',[.4 .4 .4]);set(ax,'YScale','log');
xlim(ax,[.5 3.5]);ylim(ax,[1e-5 3e-3]);xticks(ax,1:3);xticklabels(ax,{'T1-A','T1-B','T4-A'});ax.XTickLabelRotation=45;
yticks(ax,[1e-5 1e-4 1e-3]);ylabel(ax,'Factor relative discrepancy','FontSize',8.5);styleax(ax);title(ax,'Factor','FontSize',9);
ax=axes(f,'Position',[.825 .61 .14 .28]);hold(ax,'on');
semilogy(ax,1:3,v2,'s','Color',P,'MarkerFaceColor','w','MarkerSize',4.5,'LineStyle','none');
yline(ax,1e-3,':','Color',[.4 .4 .4]);set(ax,'YScale','log');
xlim(ax,[.5 3.5]);ylim(ax,[1e-8 3e-3]);xticks(ax,1:3);xticklabels(ax,{'T1-A','T1-B','T4-A'});ax.XTickLabelRotation=45;
yticks(ax,[1e-8 1e-6 1e-4 1e-3]);ylabel(ax,'1 - translation MAC','FontSize',8.5);styleax(ax);title(ax,'Mode agreement','FontSize',9);
label(94,98,'Both limits: 10^{-3}. k_2 / k_3 in kN m/rad.',8,'normal',[.4 .4 .4]);
label(94,93,'A: 2500 / \infty and B: \infty / 2500 for C005.',8,'normal',[.4 .4 .4]);

label(3,88,'c  Harmonic force reconstruction',10,'bold',ink);
label(94,88,'d  Complementary implementation checks',10,'bold',ink);
ax=axes(f,'Position',[.10 .235 .34 .205]);hold(ax,'on');
A=T(T.Check=="harmonic reconstruction",:);assert(height(A)==2);
semilogy(ax,1:2,A.Value,'o','Color',G,'MarkerFaceColor',G,'MarkerSize',5,'LineStyle','none');
yline(ax,1e-10,':','Limit 10^{-10}','FontName','Times New Roman','FontSize',8,'Color',[.4 .4 .4],'LabelHorizontalAlignment','left');
set(ax,'YScale','log');xlim(ax,[.5 2.5]);ylim(ax,[5e-14 3e-10]);xticks(ax,1:2);xticklabels(ax,{'D01 N06 X3','D01 N06 \Lambda'});
yticks(ax,[1e-13 1e-12 1e-11 1e-10]);ylabel(ax,'Relative reconstruction error','FontSize',9);styleax(ax);

patch(canvas,[94 177 177 94],[22 22 79 79],[.95 .97 .98],'EdgeColor','none');
label(97,73,'PASS  Geometry and lower bound reconstruction',8.5,'bold',G);
label(100,67,'48 designs in 8 outer blocks with 60,324 arithmetic checks',8,'normal',ink);
label(97,60,'PASS  Sector envelopes and recursion tests',8.5,'bold',G);
label(100,54,'Max scaled sector error: 3.765 x 10^{-13}',8,'normal',ink);
label(97,47,'PASS  Six identity/acceptance guards',8.5,'bold',G);
label(100,41,'Identity mutations and an invalid subunit factor',8,'normal',ink);
label(97,34,'PASS  Formal witnesses and A1/A2 reconstruction',8.5,'bold',G);
label(100,28,'48 witnesses / 2352 checks. 64 contrasts / 32 choices.',8,'normal',ink);
label(3,31,'Five directions across 16 load rows representing 14 distinct vectors.',8,'normal',[.4 .4 .4]);
label(3,14,'Analytical solutions, independent solvers and arithmetic checks verify the stated elastic model.',8,'normal',[.4 .4 .4]);
savefig(f,fullfile(out,'F08_independent_validation.fig'));
exportgraphics(f,fullfile(out,'F08_independent_validation_matlab_vector.pdf'),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(out,'F08_independent_validation.svg'),'-dsvg','-painters');
print(f,fullfile(out,'F08_independent_validation_preview.png'),'-dpng','-r180');
texts=findall(f,'Type','text');fs=arrayfun(@(h)get(h,'FontSize'),texts);fs=fs(fs>0);
receipt=struct('MATLAB',version,'FigureID','F08','FinalSize_mm',[W H],...
 'NativeGraphicsObjects',numel(findall(f)),'TextObjects',numel(texts),...
 'PatchObjects',numel(findall(f,'Type','patch')),'LineObjects',numel(findall(f,'Type','line')),...
 'ImageObjects',numel(findall(f,'Type','image')),'MinFont_pt',min(fs));
receipt.ScientificData='analytical and independent-solver checks of the selected elastic models.';
fid=fopen(fullfile(out,'figure_parameters.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(struct('FinalSize_mm',receipt.FinalSize_mm),PrettyPrint=true));fclose(fid);
close(f);f=openfig(fullfile(out,'F08_independent_validation.fig'),'invisible');assert(isempty(findall(f,'Type','image')));close(f);disp(receipt);
 function label(x,y,s,sz,wt,col)
 text(canvas,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,'Color',col,'Interpreter','tex','VerticalAlignment','middle');
 end
end
function styleax(ax)
 ax.Box='off';ax.LineWidth=.65;ax.TickDir='out';ax.FontName='Times New Roman';ax.FontSize=8.5;
 ax.XGrid='off';ax.YGrid='on';ax.XMinorGrid='off';ax.YMinorGrid='off';ax.GridColor=[.75 .78 .8];ax.GridAlpha=.3;ax.Layer='top';
end
