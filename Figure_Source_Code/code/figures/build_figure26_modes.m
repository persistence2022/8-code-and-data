function build_figure26_modes
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
stem='F26_mode_bound';
folder=fullfile(root,'figures',stem,'data');
A=readtable(fullfile(folder,'mode_comparison.csv'),'TextType','string');
B=readtable(fullfile(folder,'mode_bounds.csv'),'TextType','string');
U=readtable(fullfile(folder,'mode_controls.csv'),'TextType','string');
assert(height(A)==400&&height(B)==400&&height(U)==3);
sortkeys={'CaseID','Angle_deg','Segments','ForceField'};A=sortrows(A,sortkeys);B=sortrows(B,sortkeys);
assert(isequal(A(:,sortkeys),B(:,sortkeys)));
g=100*((B.LL+B.HH)./(B.HL+B.LH)-1);
assert(max(abs(g-B.Gamma_pct))<1e-8&&max(abs(g-A.Bound_pct))<1e-8&&all(B.GammaLower_pct>0));
for h=[0 .25]
 q=(1:4);q(:)=0;
 for i=0:1
  for j=0:1
   d1=1+2*i;d2=1.5+2*j;
   q(1+i+2*j)=(d1+d2-sqrt((d1-d2)^2+4*h^2))/2;
  end
 end
 assert(max(abs(q-U{1+(h>0),{'LL','HL','LH','HH'}}))<1.e-13);
end
A=A(~startsWith(A.CaseID,'C005'),:);
fL=A(A.Segments==8 & A.ForceField=="FixedLL",:);
fH=A(A.Segments==8 & A.ForceField=="FixedHH",:);
assert(height(fL)==96&&height(fH)==96&&isequal(fL(:,1:3),fH(:,1:3)));
group=1+2*endsWith(fL.CaseID,'T4')+(fL.Angle_deg==60);
gx=fL.Bound_pct;dy=fH.Bound_pct-gx;
r1=fL.ObservedHLtoLH_pct;r2=fL.ObservedLHtoHL_pct;
assert(all(min(r1,r2)>fL.HermiteBound_pct));
pairerr=abs(A.BoundDifference_pp);
W=180;H=147;
[f,c]=figure_start(stem,W,H);
set(f,'DefaultAxesFontSize',9,'DefaultTextFontSize',9);
set(c,'Tag','ModeBound','Clipping','off','FontSize',9);
ink=[23 36 46]/255;teal=[0 127 102]/255;violet=[119 85 142]/255;
slate=[104 116 125]/255;orange=[213 94 0]/255;blue=[0 114 178]/255;
rule=[206 215 221]/255;
cols=[blue;blue;orange;orange];syms={'o','o','^','^'};
xx=[16.8 107.8 16.8 107.8];yy=[86.5 86.5 13.55 13.55];sx=68.3;sy=49.5;
ptag={'(a)','(b)','(c)','(d)'};
for j=1:4
 lab(1.1+91.0*mod(j-1,2),yy(j)+55.8,ptag{j},11.4,ink,'left',true);
end
x0=xx(1);y0=yy(1);
s0=linspace(0,1,401);d1=3-2*s0;d2=1.5+2*s0;
xr=@(s)x0+sx*s;
yr=@(s)y0+sy*(s-.75)/1.75;
for j=0:.25:1
 gridx(xr(j),j,1);
end
for j=1:.5:2.5
 gridy(yr(j),j,1);
end
frame(1);
line(c,xr([.375 .375]),yr([.75 2.25]),'Color',slate,'LineWidth',.72,'LineStyle',':');
for mm=1:2
 h=(mm-1)/4;data=(d1+d2-sqrt((d1-d2).^2+4*h^2))/2;
 cl=violet;sty='--';sym='s';labstr='0';if mm==2,cl=teal;sty='-';sym='o';labstr='0.25';end
 line(c,xr(s0),yr(data),'LineWidth',1.32,'Color',cl,'LineStyle',sty);
 mark(xr(.375),yr(max(data)),sym,4.0,cl,cl,.8);
 lx=x0+9+(mm-1)*31;
 line(c,lx+[0 10],y0+[55.8 55.8],'LineWidth',1.25,'Color',cl,'LineStyle',sty);
 mark(lx+5,y0+55.8,sym,4.0,cl,cl,.8);
 tx(lx+12,y0+55.8,['{\itν} = ' labstr],9.35,ink,'left',0);
end
tx(x0+sx/2,y0-9.4,'Fraction of path from HL to LH',9.4,ink,'center',0);
tx(x0-13,y0+sy/2,'Critical factor',9.4,ink,'center',90);
x0=xx(2);y0=yy(2);
xr=@(s)x0+sx*s/40;
ylo=asinh(-.40/.025);yhi=asinh(2/.025);
yr=@(s)y0+sy*(asinh(s/.025)-ylo)/(yhi-ylo);
assert(all(gx>0&gx<40)&&all(dy>-.4&dy<2));
for j=0:10:40,gridx(xr(j),j,2);end
for j=[-.3 -.1 0 .1 .3 1],gridy(yr(j),j,2);end
line(c,[x0 x0+sx],yr([0 0]),'LineWidth',.77,'Color',slate);
frame(2);
groups(xr(gx),yr(dy),2);
tx(x0+sx/2,y0-9.4,'Bound at LL forces (%)',9.4,ink,'center',0);
tx(x0-13.1,y0+sy/2,'HH minus LL (pp)',9.4,ink,'center',90);
x0=xx(3);y0=yy(3);
xmax=50*ceil((max(r1)+12)/50);ymax=50*ceil((max(r2)+18)/50);
xr=@(s)x0+sx*s/xmax;yr=@(s)y0+sy*s/ymax;
for j=0:50:xmax,gridx(xr(j),j,3);end
for j=0:100:ymax,gridy(yr(j),j,3);end
q=min(xmax,ymax);line(c,xr([0 q]),yr([0 q]),'Color',slate,'LineWidth',.80,'LineStyle','--');
frame(3);
groups(xr(r1),yr(r2),3);
lab(x0+sx/2,y0-9.4,'HL mode at LH (%)',9.4,ink,'center',false);
tx(x0-13,y0+sy/2,'LH mode at HL (%)',9.4,ink,'center',90);
x0=xx(4);y0=yy(4);
assert(min(pairerr)>0);
lo=floor(log10(min(pairerr)));hi=log10(max(pairerr))+.14;
xr=@(s)x0+sx*s/100;yr=@(s)y0+sy*(log10(s)-lo)/(hi-lo);
for j=0:25:100,gridx(xr(j),j,4);end
for j=lo:hi
 yrow=yr(10^j);
 line(c,[x0 x0+sx],[yrow yrow],'Color',rule,'LineWidth',.4);
 tx(x0-1.75,yrow,['10^{' val(j) '}'],9.1,ink,'right',0);
end
frame(4);
for mm=1:2
 ns=4*mm;v=sort(pairerr(A.Segments==ns));assert(numel(v)==192);
 cl=violet;sty='--';sym='s';if mm==2,cl=teal;sty='-';sym='o';end
 xperc=((1:numel(v))'-.5)*100/numel(v);
 line(c,xr(xperc),yr(v),'LineStyle',sty,'LineWidth',1.21,'Color',cl);
 p=10:23:190;
 mark(xr(xperc(p)),yr(v(p)),sym,3.9,cl,'w',.92);
 lx=x0+9+(mm-1)*30;
 line(c,lx+[0 10],y0+[55.8 55.8],'LineWidth',1.25,'Color',cl,'LineStyle',sty);
 mark(lx+5,y0+55.8,sym,4.0,cl,'w',.86);
 tx(lx+12,y0+55.8,['{\itn} = ' num2str(ns)],9.35,ink,'left',0);
end
lab(x0+sx/2,y0-9.4,'Percentile',9.4,ink,'center',false);
tx(x0-13.3,y0+sy/2,'Absolute difference (pp)',9.4,ink,'center',90);
setappdata(f,'PanelDesignComplete',true);
set(f,'FileName','');
study_export_figure(f,root,stem,stem,[W H],'Common field bound and transfer of the two critical Ritz modes. The spring controls keep axial forces fixed.');
 function gridx(x1,num,idx)
  line(c,[x1 x1],yy(idx)+[0 sy],'Color',rule,'LineWidth',.41);
  lab(x1,yy(idx)-3.52,val(num),9.15,ink,'center',false);
 end
 function gridy(y1,num,idx)
  line(c,xx(idx)+[0 sx],[y1 y1],'Color',rule,'LineWidth',.41);
  lab(xx(idx)-1.6,y1,val(num),9.15,ink,'right',false);
 end
 function groups(xval,yval,idx)
  for m=[1 3 2 4]
   cl=cols(m,:);fcolor=cl;if mod(m,2)==0,fcolor='none';end
   who=group==m;
   sz=[4.1 4.1 4.5 4.5];
   mark(xval(who),yval(who),syms{m},sz(m),cl,fcolor,.83);
   labx=xx(idx)-.3+(m-1)*17.3;
   mark(labx,yy(idx)+55.8,syms{m},sz(m),cl,fcolor,.85);
   labn='X3';if m>2,labn=char(923);end
   lab(labx+1.95,yy(idx)+55.8,[labn ' ' num2str(30+30*(mod(m,2)==0)) char(176)],9.05,ink,'left',false);
  end
 end
 function s=val(num)
  if abs(num)<1e-9,num=0;end
  s=strrep(sprintf('%g',num),'-',char(8722));
 end
 function frame(i1)
  line(c,xx(i1)+[0 sx sx 0 0],yy(i1)+[0 0 sy sy 0],'LineWidth',.75,'Color',ink);
 end
 function lab(x1,y1,str,fs,col,hor,bold)
  wt='normal';if bold,wt='bold';end
  text(c,x1,y1,str,'Color',col,'FontName','Times New Roman','FontWeight',wt,'FontSize',fs,...
   'Interpreter','none','HorizontalAlignment',hor,'VerticalAlignment','middle','Clipping','off');
 end
 function tx(x1,y1,str,fs,col,hor,rot)
  text(c,x1,y1,str,'Color',col,'FontName','Times New Roman','FontSize',fs,'Interpreter','tex',...
   'HorizontalAlignment',hor,'Rotation',rot,'VerticalAlignment','middle','Clipping','off');
 end
 function mark(x1,y1,style,sz,color,fill,lw)
  line(c,x1,y1,'LineStyle','none','Marker',style,'MarkerEdgeColor',color,'MarkerFaceColor',fill,'MarkerSize',sz,'LineWidth',lw);
 end
end

