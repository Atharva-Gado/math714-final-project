close all
clear all
clc

normType = Inf;

xPlot = 0.0625:0.0625:0.9375; xPlot=xPlot';
yPlot = 0.0625:0.0625:1.9375; yPlot=yPlot';

U_lid = 1;
Lx = 1;
Ly = 2;

NArr = [8 16 32 64];
dxArr = 1./NArr;
UPlot = zeros(length(NArr),length(yPlot));
VPlot = zeros(length(NArr),length(xPlot));

colors = parula(4);

[fig1,ax1] = makePlot("$y/L_y$","$u/U_{lid}$",[1 1],[])
[fig2,ax2] = makePlot("$x/L_x$","$v/U_{lid}$",[6 1],[])


[fig3,ax3] = makePlot("$\Delta x/L_x$","",[11 1],[]);
if normType == 2
    ylabel(ax3,"$L_2(u)/U_{lid}$")
elseif normType == Inf
    ylabel(ax3,"$L_\infty/U_{lid}$")
else
    error("err")
end


xscale(ax3,'log');
yscale(ax3,'log');

for k = 1:length(NArr)
    load("COMPACT4" + "/N"+num2str(NArr(k))+".mat","I","J","w","tRun","tSave");

    U = zeros(J+2,I+1);
    V = zeros(J+1,I+2);

    Nu = J*(I-1);

    dx = Lx/I;
    dy = Ly/J;

    x = ((1:I)-0.5)*dx;
    y = ((1:J)-0.5)*dy;

    U(2:J+1,2:I) = reshape(w(1:Nu),J,I-1);
    V(2:J,2:I+1) = reshape(w(Nu+1:end),J-1,I);

    U(1,2:I) = -U(2,2:I);
    U(J+2,2:I) = 2*U_lid-U(J+1,2:I);

    V(2:J,1) = -V(2:J,2);
    V(2:J,I+2) = -V(2:J,I+1);

    Uc = (U(2:J+1,1:I)+U(2:J+1,2:I+1))/2;
    Vc = (V(1:J,2:I+1)+V(2:J+1,2:I+1))/2;

    [X,Y] = meshgrid(x,y);

    xLine = 0.5;
    yLine = 1.5;

    u_mid = U(2:J+1,round(xLine/dx)+1).';
    v_mid = V(round(yLine/dy)+1,2:I+1);

    UPlot(k,:) = interp1([0,y,Ly],[0,u_mid,U_lid],yPlot,'spline');

    VPlot(k,:) = interp1([0,x,Lx],[0,v_mid,0],xPlot,'spline');
end

r=2;
epsilon23 = UPlot(2,:) - UPlot(3,:);
epsilon12 = UPlot(3,:) - UPlot(4,:);
ratio = epsilon23./epsilon12;
valid = isfinite(ratio) & (ratio > 0);
p_local = log(abs(ratio(valid)))/log(r);
p = mean(p_local);
U_ext = UPlot(4,:) + (UPlot(4,:) - UPlot(3,:))/(r^p-1);
plot(ax1,yPlot/Ly,U_ext,'o','color','k')

epsilon23 = VPlot(2,:) - VPlot(3,:);
epsilon12 = VPlot(3,:) - VPlot(4,:);
ratio = epsilon23./epsilon12;
valid = isfinite(ratio) & (ratio > 0);
p_local = log(abs(ratio(valid)))/log(r);
p = mean(p_local);
V_ext = VPlot(4,:) + (VPlot(4,:) - VPlot(3,:))/(r^p-1);
p(5) = plot(ax2,xPlot,V_ext,'o','color','k')

for k=1:length(NArr)
    p(k) = plot(ax1,yPlot/Ly,UPlot(k,:),'linewidth',1,'color',colors(k,:))
    plot(ax2,xPlot,VPlot(k,:),'linewidth',1,'color',colors(k,:))
end
ylim(ax1,[-0.4 0.8])

legend(ax1,p,"$N=8$","$N=16$","$N=32$","$N=64$","Extrap.",'interpreter','latex','location','northwest')

for k=1:4
    errNorm2U(k) = norm(UPlot(k,:) - U_ext,Inf);
    errNorm2V(k) = norm(VPlot(k,:) - V_ext,Inf);
end

plot(ax3,dxArr,errNorm2U,'-o','color','red','linewidth',1.5,'markerfacecolor','red')
plot(ax3,dxArr,errNorm2V,'-o','color','blue','linewidth',1.5,'markerfacecolor','blue')

ylim(ax3,[1e-6 1e-1])
xlim(ax3,[1e-2 2e-1])

y0 = 1e-1; x0 = 2e-1;

p=4; A=y0/x0^p;
plot(ax3,[1e-2 2e-1],A*[1e-2 2e-1].^p,'k-','linewidth',1.5)
legend(ax3,"$L_\infty(u)/U_{lid}$","$L_\infty(v)/U_{lid}$","$\mathcal{O}(\Delta x^4)$",'interpreter','latex','location','southeast')

exportgraphics(fig1,'figures/Uvelocity_withExtrap.pdf',Resolution=300)
exportgraphics(fig2,'figures/Vvelocity_withExtrap.pdf',Resolution=300)
exportgraphics(fig3,'figures/convergenceAnalysis_withExtrap.pdf',Resolution=300)