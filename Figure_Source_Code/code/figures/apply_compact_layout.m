function report=apply_compact_layout(f,id)


if strcmp(id,'F01'),report=[];return;end

if strcmp(id,'F13'),for a=findall(f,'Type','axes')',if ~isempty(findall(a,'Type','bar')),a.Layer='bottom';end,end,end
if isappdata(f,'CompactLayout_mm'),report=getappdata(f,'CompactLayout_mm');return;end
cfg=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'compact_layout.json')));cfg=cfg(strcmp({cfg.FigureID},id));assert(numel(cfg)==1);
f.PaperUnits='centimeters';wh=reshape(f.PaperSize*10,1,[]);assert(max(abs(wh-reshape(cfg.BeforeSize_mm,1,[])))<1e-6);H=wh(2);bands=cfg.RemovedPhysicalBands_mm;if isempty(bands),bands=zeros(0,2);elseif isvector(bands),bands=reshape(bands,1,2);end;Hnew=cfg.FinalSize_mm(2);
aa=findall(f,'Type','axes');lg=findall(f,'Type','legend');lp=cell(numel(lg),1);for i=1:numel(lg),lg(i).Units='normalized';lp{i}=lg(i).Position.*[wh wh];end
if cfg.RemoveTopRowRepeatedXLabel
 for a=aa',a.Units='normalized';p=a.Position.*[wh wh];if p(2)>110&&p(3)<40&&contains(string(a.XLabel.String),'Panel count'),a.XLabel.String='';end,end
end
for a=aa'
 a.Units='normalized';p=a.Position;
 if max(abs(p-[0 0 1 1]))<1e-8
  lo=a.YLim(1);span=diff(a.YLim);
  for h=a.Children'
   if strcmp(h.Type,'text'),q=h.Position;q(2)=mapy((q(2)-lo)*H/span,bands);if cfg.ExpandPairWidth_mm>0&&strcmp(h.Tag,'PublicationPanelLabel')&&q(1)>90,q(1)=q(1)-cfg.ExpandPairWidth_mm;end;h.Position=q;
   elseif isprop(h,'YData'),h.YData=mapy((h.YData-lo)*H/span,bands);end
  end
  a.YLim=[0 Hnew];
 else
  q=p.*[wh wh];
  if ~cfg.AllowAxisHeightChange
   for b=1:size(bands,1),assert(min(q(2)+q(4),bands(b,2))-max(q(2),bands(b,1))<1e-8,'CompactLayout:PlotIntersection','Whitespace band intersects a quantitative plot.');end
  end
  y0=mapy(q(2),bands);y1=mapy(q(2)+q(4),bands);q(2)=y0;q(4)=y1-y0;
  if cfg.ExpandPairWidth_mm>0,if q(1)>90,q(1)=q(1)-cfg.ExpandPairWidth_mm;end;q(3)=q(3)+cfg.ExpandPairWidth_mm;end
  a.Position=q./[wh(1) Hnew wh(1) Hnew];
 end
end
for i=1:numel(lg),q=lp{i};q(2)=mapy(q(2),bands);lg(i).Location='none';lg(i).Position=q./[wh(1) Hnew wh(1) Hnew];end
f.Units='centimeters';q=f.Position;q(3:4)=[wh(1) Hnew]/10;f.Position=q;f.PaperSize=[wh(1) Hnew]/10;f.PaperPosition=[0 0 wh(1) Hnew]/10;f.PaperPositionMode='manual';
report=struct('FigureID',id,'BeforeSize_mm',wh,'FinalSize_mm',[wh(1) Hnew],'RemovedPhysicalBands_mm',bands,'PlotWidthExpansion_mm',cfg.ExpandPairWidth_mm);setappdata(f,'CompactLayout_mm',report);drawnow;
end
function z=mapy(y,bands)
z=y;for b=1:size(bands,1),z=z-min(max(y-bands(b,1),0),diff(bands(b,:)));end
end
