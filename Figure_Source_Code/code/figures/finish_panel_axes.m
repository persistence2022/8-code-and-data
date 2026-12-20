function finish_panel_axes(f)
for ax=findall(f,'Type','axes')'
 if strcmp(ax.XScale,'log'),ax.XMinorTick='off';end
 if strcmp(ax.YScale,'log'),ax.YMinorTick='off';end
 if ismember(ax.Tag,{'DataMagnification','PairedMinimaDifference'})
    ax.TickLength=[.01 .025];
    if isprop(ax.XAxis,'TickLabelGapOffset')
        ax.XAxis.TickLabelGapOffset=0;
        ax.YAxis.TickLabelGapOffset=0;
    end
 end
end
drawnow;
end
