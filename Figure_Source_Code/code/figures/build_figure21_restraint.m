function build_figure21_restraint
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
stem='F21_restraint_map';
folder=fullfile(root,'figures',stem,'data');
A=readtable(fullfile(folder,'grid_states.csv'),'TextType','string');
B=readtable(fullfile(folder,'stiffness_edges.csv'),'TextType','string');
assert(height(A)==100 && height(B)==160)
levels=[250 1000 2500 10000 100000];
labels={'0.25','1','2.5','10','100'};
W=180;H=68;
[f,c]=figure_start(stem,W,H);
set(f,'DefaultAxesFontSize',9,'DefaultTextFontSize',9);
set(c,'Tag','OrderedStiffnessGrid','Clipping','off','FontSize',9);
ink=[23 36 46]/255;teal=[0 127 102]/255;violet=[119 85 142]/255;
slate=[104 116 125]/255;orange=[213 94 0]/255;blue=[0 114 178]/255;
rule=[220 226 230]/255;
x0=[14 57 100 143];y0=25;dx=7.85;dy=7.85;
cases=["C005_T1","C005_T1","C005_T4","C005_T4"];
dirs=[30 60 30 60];letters='abcd';
for p=1:4
 name=cases(p);deg=dirs(p);
 pt=A(A.CaseID==name&A.Angle_deg==deg,:);
 t=B(B.CaseID==name&B.Angle_deg==deg,:);
 assert(height(pt)==25 && height(t)==40);
 x=x0(p)+(0:4)*dx;y=y0+(0:4)*dy;
 if p==1
   annotate(1.1,64,['(' letters(p) ')'],11.2,ink,'left',true);
 else
   annotate(x(1)-5.5,64,['(' letters(p) ')'],11.2,ink,'left',true);
 end
 if p<=2
   col=blue;shape='o';model='X3';
 else
   col=orange;shape='^';model=char(923);
 end
 point(x(1)+9.1,64,shape,5.1,col,col,0.6);
 annotate(x(1)+11.5,64,model,10,col,'left',true);
 annotate(x(1)+21,64,[num2str(deg) char(176)],9.5,ink,'left',false);
 for z=1:5
   annotate(x(z),20.8,labels{z},8.8,ink,'center',false);
   if p==1,annotate(x(1)-2.4,y(z),labels{z},8.8,ink,'right',false);end
 end
 if p>1
  plot(c,[x(1)-5.9 x(1)-5.9],[19.2 58.8],'-','Color',rule,'LineWidth',0.45);
 end
 for j=1:height(t)
  a=find(levels==t.Low_kNm(j));b=find(levels==t.High_kNm(j));
  q=find(levels==t.Other_kNm(j));assert(b==a+1&&numel(q)==1);
  if t.Axis(j)==2
   X=x([a b]);Y=y([q q]);
  else
   X=x([q q]);Y=y([a b]);
  end
  idx=find(pt.K2_kNm==levels(findidx(X(1),x))&pt.K3_kNm==levels(findidx(Y(1),y)));
  assert(numel(idx)==1 && pt.AboveUnit(idx)==t.LowAboveUnit(j));
  idx=find(pt.K2_kNm==levels(findidx(X(2),x))&pt.K3_kNm==levels(findidx(Y(2),y)));
  assert(numel(idx)==1 && pt.AboveUnit(idx)==t.HighAboveUnit(j));
  edgeline(X,Y,t.Category(j));
 end
 for j=1:height(pt)
  a=find(levels==pt.K2_kNm(j));b=find(levels==pt.K3_kNm(j));
  assert((pt.Alpha4_L(j)>1&&pt.Alpha8_L(j)>1&&pt.AboveUnit(j))||...
     (pt.Alpha4_U(j)<1&&pt.Alpha8_U(j)<1&&~pt.AboveUnit(j)));
  fill='w';if ~pt.AboveUnit(j),fill=ink;end
  point(x(a),y(b),'o',4.4,ink,fill,0.83);
 end
end
text(c,2.5,40.7,'{\itk}_3 (MN m/rad)','Interpreter','tex','FontName','Times New Roman',...
 'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',9.4,'Color',ink,'Rotation',90);
text(c,91,15.45,'{\itk}_2 (MN m/rad)','Interpreter','tex','FontName','Times New Roman',...
 'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',9.4,'Color',ink);
plot(c,[2 178],[11.8 11.8],'-','Color',rule,'LineWidth',.45);
names={'Reinforcing','Opposing','Sign change','Net loss'};
kind=["reinforced","opposed","mixed","loss"];left=[2.7 34.4 63.8 97.6];
for j=1:4
 x=left(j);edgeline([x x+8.4],[6.4 6.4],kind(j));
 annotate(x+10.3,6.4,names{j},9,ink,'left',false);
end
plot(c,[125.5 125.5],[2 10],'-','Color',rule,'LineWidth',.55);
point(132,6.4,'o',4.4,ink,'w',.83);point(156.0,6.4,'o',4.4,ink,ink,.83);
for k=1:2
 s={' > 1',' < 1'};xx=[135 159];
 text(c,xx(k),6.4,['{\it' char(945) '}' s{k}],'Interpreter','tex','FontName','Times New Roman',...
 'FontSize',9.5,'HorizontalAlignment','left','VerticalAlignment','middle','Color',ink);
end
setappdata(f,'PanelDesignComplete',true);
set(f,'FileName','');
study_export_figure(f,root,stem,stem,[W H],'Equilibrium and exchanged force fields for two meshes.');
 function z=findidx(value,axisvalues)
   z=find(axisvalues==value);assert(numel(z)==1)
 end
 function annotate(x,y,str,fs,col,hor,weight)
   wt='normal';if weight,wt='bold';end
   text(c,x,y,str,'Color',col,'FontName','Times New Roman','FontWeight',wt,'FontSize',fs,...
        'Interpreter','none','HorizontalAlignment',hor,'VerticalAlignment','middle','Clipping','off');
 end
 function point(x,y,style,sz,cc,fill,lw)
   line(c,x,y,'LineStyle','none','Marker',style,'MarkerEdgeColor',cc,'MarkerFaceColor',fill,'MarkerSize',sz,'LineWidth',lw);
 end
 function edgeline(X,Y,kd)
   switch kd
    case "reinforced"
     line(c,X,Y,'LineStyle','-','LineWidth',1.37,'Color',teal);
    case "opposed"
     for jj=0:2
      t1=(jj+[0.13 0.87])/3;
      line(c,X(1)+t1*diff(X),Y(1)+t1*diff(Y),'LineWidth',1.12,'Color',slate);
     end
    case "mixed"
     line(c,X,Y,'LineWidth',1.35,'Color',violet);
     point(mean(X),mean(Y),'d',4.75,violet,'w',1.05);
    case "loss"
     line(c,X,Y,'LineWidth',2.3,'Color',orange);
     point(mean(X),mean(Y),'v',5.1,orange,orange,.9);
    otherwise
     error('Unknown stiffness interval type.')
   end
 end
end

