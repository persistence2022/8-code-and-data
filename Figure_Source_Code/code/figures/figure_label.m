function h=figure_label(ax,x,y,s,sz,wt,col)
if nargin<7,col=[.09 .14 .18];end
h=text(ax,x,y,s,'FontName','Times New Roman','FontSize',sz,'FontWeight',wt,...
 'Color',col,'Interpreter','tex','VerticalAlignment','middle');
end
