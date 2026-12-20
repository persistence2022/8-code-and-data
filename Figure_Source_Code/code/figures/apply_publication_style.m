function report=apply_publication_style(f,figureID)


if strcmp(figureID,'F01'),report=[];return;end
if isappdata(f,'PublicationPanelStyle'),report=getappdata(f,'PublicationPanelStyle');apply_variable_typography(f);return;end
cfg=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'publication_panel_style.json')));cfg=cfg(strcmp({cfg.FigureID},figureID));
tt=findall(f,'Type','text');removed=strings(0,1);letters=strings(0,1);
for j=1:numel(tt)
 t=tt(j);s=string(t.String);if isempty(s),continue;end;s=join(s(:),' ');
 t.FontName='Times New Roman';if t.FontSize>0,t.FontSize=9;end
 tok=regexp(char(s),'^([a-z])  (.+)','tokens','once');
 if ~isempty(tok)
  t.String=['(' tok{1} ')'];t.FontWeight='bold';t.FontSize=11;t.Color=[.09 .14 .18];t.HorizontalAlignment='left';t.VerticalAlignment='middle';t.Tag='PublicationPanelLabel';letters(end+1)=string(tok{1});continue;
 end
 if any(strcmp(cfg.DropTexts,char(s))),removed(end+1)=s;delete(t);continue;end
 if strcmp(figureID,'F08')&&startsWith(s,'PASS  ')
  s=erase(s,'PASS  ');s=erase(s,'Formal ');s=replace(s,'Six identity/acceptance guards','Six identity and acceptance tests');v=char(s);v(1)=upper(v(1));t.String=v;
 end
 if ismember(figureID,{'F19','F20'})
  q=regexp(char(s),'^([-+]?\d+\.?\d*)[eE]([-+]?\d+)$','tokens','once');
  if ~isempty(q),t.String=sprintf('%s \\times 10^{%d}',q{1},str2double(q{2}));t.Interpreter='tex';end
 end
 p=t.Parent;
 if isprop(p,'Title')&&isequal(p.Title,t)
  if ismember(figureID,{'F04','F11'})

   pos=t.Position; t.String='';text(p,.98,.96,char(s),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top','FontName','Times New Roman','FontSize',9,'FontWeight','normal','Interpreter','tex','Tag','GeometryIdentifier');
  else
   removed(end+1)=s;t.String='';
  end
 end
end

if strcmp(figureID,'F03')
 pp=findall(f,'Type','patch');for j=1:numel(pp),p=pp(j).Parent;if max(abs(p.Position-[0 0 1 1]))<1e-8&&max(pp(j).YData)<40,delete(pp(j));end,end
end
aa=findall(f,'Type','axes');
for j=1:numel(aa)
 a=aa(j);a.FontName='Times New Roman';a.FontSize=9;a.LineWidth=.65;a.TickDir='out';a.GridAlpha=.20;a.GridColor=[.75 .78 .8];a.Layer='top';
 if strcmp(figureID,'F16')&&contains(string(a.ZLabel.String),'Critical factor')
  a.ZLabel.String=strrep(a.ZLabel.String,'\lambda','\alpha');
 end
 if strcmp(figureID,'F18')&&contains(string(a.YLabel.String),'\lambda_{X3}')
  a.YLabel.String=strrep(a.YLabel.String,'\lambda','\alpha');
 end
end
lg=findall(f,'Type','legend');legpos=zeros(numel(lg),4);
for j=1:numel(lg),lg(j).FontName='Times New Roman';lg(j).FontSize=9;lg(j).Box='off';lg(j).AutoUpdate='off';lg(j).Units='normalized';legpos(j,:)=lg(j).Position;end


old=[0 .447 .698;.835 .369 0;0 .498 .4;.46 .32 .60;.467 .333 .557];
new=[0 114 178;213 94 0;0 127 102;119 85 142;119 85 142]/255;
hh=findall(f);props={'Color','EdgeColor','FaceColor','MarkerFaceColor','MarkerEdgeColor'};
for j=1:numel(hh)
 for k=1:numel(props)
  if ~isprop(hh(j),props{k}),continue;end
  v=hh(j).(props{k});if ~isnumeric(v)||~isequal(size(v),[1 3]),continue;end
  for n=1:size(old,1),if max(abs(v-old(n,:)))<.0001,hh(j).(props{k})=new(n,:);break;end,end
 end
 if strcmp(hh(j).Type,'line')
  if hh(j).LineWidth>=.8&&hh(j).LineWidth<=1.2,hh(j).LineWidth=1;end
 end
end

if strcmp(figureID,'F15')
 c=aa(arrayfun(@(a)max(abs(a.Position-[0 0 1 1]))<1e-8,aa));
 cols=[.64 .67 .69;0 127/255 102/255;119/255 85/255 142/255];
 xs=[18 46 69];names={'Original','2500','25000'};
 for j=1:3
  line(c,[xs(j) xs(j)+5],[58 58],'Color',cols(j,:),'LineWidth',1);
  text(c,xs(j)+6,58,names{j},'FontName','Times New Roman','FontSize',9,'VerticalAlignment','middle');
 end
 for j=1:2
  x=[18 48];styles={'-','--'};names={'X3','\Lambda'};
  line(c,[x(j) x(j)+5],[53 53],'Color',[.09 .14 .18],'LineWidth',1,'LineStyle',styles{j});
  text(c,x(j)+6,53,names{j},'FontName','Times New Roman','FontSize',9,'VerticalAlignment','middle');
 end
end

f.Units='centimeters';H=f.Position(4)*10;cut=cfg.BottomCrop_mm;
bands=zeros(0,2);
if strcmp(figureID,'F04'),bands=[101 118];end
if strcmp(figureID,'F11'),bands=[169 180];end
if strcmp(figureID,'F15'),bands=[62 74;142 150];end
if strcmp(figureID,'F08'),bands=[159 168];end
if strcmp(figureID,'F06'),bands=[140 149];end
if strcmp(figureID,'F13'),bands=[21 27;35 40];end
newH=mapy(H,bands)-cut;


can=aa(arrayfun(@(a)max(abs(a.Position-[0 0 1 1]))<1e-8,aa));
for a=can'
 ch=a.Children;
 for j=1:numel(ch)
  if strcmp(ch(j).Type,'text'),q=ch(j).Position;q(2)=mapy(q(2),bands);ch(j).Position=q;
  elseif isprop(ch(j),'YData'),ch(j).YData=mapy(ch(j).YData,bands);end
 end
end
for j=1:numel(aa)
 a=aa(j);a.Units='normalized';p=a.Position;
 if max(abs(p-[0 0 1 1]))<1e-8
  a.YLim=[cut mapy(H,bands)];
 else
  y0=mapy(p(2)*H,bands);y1=mapy((p(2)+p(4))*H,bands);a.Position=[p(1) (y0-cut)/newH p(3) (y1-y0)/newH];
 end
end
for j=1:numel(lg)
 p=legpos(j,:);lg(j).Position=[p(1) (mapy(p(2)*H,bands)-cut)/newH p(3) p(4)*H/newH];
end
p=f.Position;p(4)=newH/10;f.Position=p;f.PaperUnits='centimeters';f.PaperSize=[p(3) p(4)];f.PaperPosition=[0 0 p(3) p(4)];f.PaperPositionMode='manual';
if strcmp(figureID,'F06')
 lg(1).Location='none';lg(1).Position=[.235 .19 .23 .11];
end
if strcmp(figureID,'F18')
 for j=1:numel(lg)
  if any(contains(string(lg(j).String),'Direct spring'))
   lg(j).NumColumns=2;lg(j).ItemTokenSize=[9 8];lg(j).Position=[.11 64/newH .36 10/newH];
  end
 end
end
report=struct('FigureID',figureID,'PanelCount',numel(letters),'Letters',sort(letters),'RemovedTexts',removed,'FinalSize_mm',[p(3)*10 newH]);setappdata(f,'PublicationPanelStyle',struct('FigureID',figureID,'FinalSize_mm',report.FinalSize_mm));apply_variable_typography(f);drawnow;
end
function z=mapy(y,bands)
z=y;for b=1:size(bands,1),z=z-min(max(y-bands(b,1),0),diff(bands(b,:)));end
end
