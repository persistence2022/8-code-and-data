function build_figure24_starts
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
stem='F24_sizing_paths';fld=fullfile(root,'figures',stem,'data');
A=sortrows(readtable(fullfile(fld,'effective_length.csv'),'TextType','string'),'Pair');
T=sortrows(readtable(fullfile(fld,'mass_partition.csv'),'TextType','string'),'Pair');
assert(height(A)==24 && height(T)==24 && isequal(A.Pair,T.Pair));
assert(sum(T.NominalReversal)==9 && all(T.TotalShift_kg>0));
assert(max(abs(T.TotalShift_kg-(T.LegTerm_kg+T.AreaTerm_kg+T.LengthTerm_kg+T.CrossbarTerm_kg)))<1e-6);
W=180;H=157;
[f,c]=figure_start(stem,W,H);
set(f,'DefaultAxesFontSize',9.1,'DefaultTextFontSize',9.1);
set(c,'Tag','SectionStartingPoints','Clipping','off','FontSize',9.1);
ink=[23 36 46]/255;teal=[0 127 102]/255;violet=[119 85 142]/255;
slate=[93 108 120]/255;orange=[213 94 0]/255;blue=[0 114 178]/255;
rule=[191 205 214]/255;lt=[238 244 247]/255;grey=[140 162 178]/255;
white=[1 1 1];pale=[176 209 223]/255;colours=[teal;violet;slate;pale];
top=140.2;pitch=5.25;bot=top-24*pitch;
lab(1.0,153.35,'(a)',11.5,ink,'left',true);
lab(62.5,153.35,'(b)',11.5,ink,'left',true);
lab(119.5,153.35,'(c)',11.5,ink,'left',true);
point(12.3,153.25,'s',4.9,slate,white,1.0);
lab(15.1,153.25,'Continuous',9.05,ink,'left',false);
point(37.0,153.25,'d',5.25,violet,violet,.7);
lab(40.0,153.25,'Catalogue',9.05,ink,'left',false);
lab(1.3,145.65,'Block',9,ink,'left',false);
text(c,15.5,145.65,'{\itN}','Color',ink,'FontName','Times New Roman','FontSize',9.3,'Interpreter','tex','HorizontalAlignment','center','VerticalAlignment','middle');
point(74.1,153.25,'o',4.7,slate,white,1.0);lab(76.7,153.25,'Small start',9.05,ink,'left',false);
point(97.9,153.25,'s',4.85,slate,slate,.60);lab(100.7,153.25,'Mid start',9.05,ink,'left',false);
lab(78.6,145.65,'X3 lighter',9.05,blue,'center',false);
lab(105.05,145.65,[char(923) ' lighter'],9.05,orange,'center',false);
legs={'Length term','Area term','Legs','Crossbars'};
curve([121.1 121.1],[144.40 148.00],ink,1.3,'-');
lab(122.9,146.2,'Net',9.05,ink,'left',false);
for i=1:4
 x0=[130.6 157.0 130.6 157.0];y0=[153.25 153.25 146.2 146.2];
 box(x0(i),y0(i)-1.16,3.2,2.32,colours(i,:));lab(x0(i)+4.8,y0(i),legs{i},8.95,ink,'left',false);
end
for b=1:8
 i=3*b-2;yc=top-(i+.5)*pitch;
 if mod(b,2)==0,box(.7,yc-1.5*pitch,178.6,3*pitch,lt);end
 lab(1.4,yc,char(extractBefore(T.Pair(i),"_")),9.1,ink,'left',true);
 for j=i:i+2,lab(15.5,top-(j-.5)*pitch,num2str(T.N(j)),9,ink,'center',false);end
end
curve([.7 179.3],[top top],rule,.6,'-');curve([.7 179.3],[bot bot],rule,.6,'-');
a=@(n)20.2+(n-1.18)*39.4/.38;
b=@(x)63.2+(x+140)*52.6/240;
g=@(x)121.6+(x+12)*55.4/117;
for x=1.2:.1:1.51
 curve(a(x)*[1 1],[bot top],rule,.51,'-');lab(a(x),10.85,sprintf('%.1f',x),8.8,ink,'center',false);
end
for x=[-120 -60 0 60]
 col=rule;lw=.51;if x==0,col=ink;lw=.81;end
 curve(b(x)*[1 1],[bot top],col,lw,'-');
 lab(b(x),10.85,strrep(num2str(x),'-',char(8722)),8.9,ink,'center',false);
end
for x=[-10 0:25:100]
 col=rule;lw=.51;if x==0,col=ink;lw=.75;end
 curve(g(x)*[1 1],[bot top],col,lw,'-');lab(g(x),10.85,strrep(num2str(x),'-',char(8722)),8.9,ink,'center',false);
end
for i=1:24
 yc=top-(i-.5)*pitch;v=A.GroupedEquality(i);w=A.CatalogueThreshold(i);
 curve(a([v w]),[yc+.92 yc-.92],grey,.84,'-');
 point(a(v),yc+.92,'s',4.50,slate,white,.95);point(a(w),yc-.92,'d',4.7,violet,violet,.60);
 low=T.SmallGap_kg(i)/1000;high=T.MidGap_kg(i)/1000;
 assert(low>=-140 && high<=100 && high>low);
 lc=orange;hc=orange;
 if low<0,lc=blue;end
 if high<0,hc=blue;end
 curve(b([low high]),[yc yc],grey,1.09,'-');
 point(b(low),yc,'o',5.35,lc,white,1.08);
 point(b(high),yc,'s',4.75,hc,hc,.55);
 z=[T.LengthTerm_kg(i) T.AreaTerm_kg(i) T.LegTerm_kg(i) T.CrossbarTerm_kg(i)]/1000;
 prev=0;neg=0;
 for j=1:4
  if z(j)>=0
   x0=prev;prev=prev+z(j);
  else
   neg=neg+z(j);x0=neg;
  end
  box(g(x0),yc-1.41,g(x0+abs(z(j)))-g(x0),2.82,colours(j,:));
 end
 assert(neg>=-10 && prev<=105);
 net=g(T.TotalShift_kg(i)/1000);
 assert(abs(prev+neg-T.TotalShift_kg(i)/1000)<1e-8);
 curve([net net],yc+[-1.83 1.83],ink,1.22,'-');
end
lab(39.4,4.35,'Effective length factor',9.4,ink,'center',false);
lab(89.7,4.35,'Mass difference (t)',9.4,ink,'center',false);
lab(150.3,4.35,'Change in difference (t)',9.4,ink,'center',false);
setappdata(f,'PanelDesignComplete',true);set(f,'FileName','');
study_export_figure(f,root,stem,stem,[W H],'Thresholds for brace mass and fixed count differences after nominal sizing.');
 function lab(x,y,str,fs,col,hor,bold)
  wt='normal';if bold,wt='bold';end
  text(c,x,y,str,'Color',col,'FontName','Times New Roman','FontWeight',wt,'FontSize',fs,...
   'Interpreter','none','HorizontalAlignment',hor,'VerticalAlignment','middle','Clipping','off');
 end
 function curve(x,y,col,lw,ls)
  line(c,x,y,'Color',col,'LineWidth',lw,'LineStyle',ls);
 end
 function box(x,y,sx,sy,col)
  patch(c,'XData',x+[0 sx sx 0],'YData',y+[0 0 sy sy],'FaceColor',col,'EdgeColor','none');
 end
 function point(x,y,style,sz,color,fill,lw)
  line(c,x,y,'LineStyle','none','Marker',style,'MarkerSize',sz,'MarkerEdgeColor',color,...
   'MarkerFaceColor',fill,'LineWidth',lw);
 end
end
