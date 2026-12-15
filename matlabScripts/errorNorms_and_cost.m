%% Run this in one of the Reynolds number folders where all the solvers are
%% DNS data from Maarchi
close all
clear all
clc

normType = Inf;

CPUs = 1;

data = readmatrix("DNS_Marchi.csv");
U_exp = data(1:15,4); %columns are Re=0.01, Re=10, Re=100, Re=400, Re=400
V_exp = data(16:end,4); %columns are Re=0.01, Re=10, Re=100, Re=400, Re=400

xPlot = 0.0625:0.0625:0.9375; xPlot=xPlot';
yPlot = xPlot;

U_lid = 1;
Lx = 1;
Ly = 1;

upwindStrings = ["UP1","UP2","BUP4","COMPACT4"];
NArr = [8 16 32 64];
dxArr = 1./NArr;
colors = parula(length(upwindStrings));
UPlot = zeros(length(NArr),length(xPlot));
VPlot = zeros(length(NArr),length(xPlot));

[fig1,ax1] = makePlot("$\Delta x/L_x$","",[1 1],[1 1 3.2 3]);
if normType == 2
    ylabel(ax1,"$L_2(u)/U_{lid}$")
elseif normType == Inf
    ylabel(ax1,"$L_\infty(u)/U_{lid}$")
else
    error("err")
end


[fig2,ax2] = makePlot("$\Delta x/L_x$","",[6 1],[1 1 5 3]);
if normType == 2
    ylabel(ax2,"$L_2(v)/U_{lid}$")
elseif normType == Inf
    ylabel(ax2,"$L_\infty(v)/U_{lid}$")
else
    error("err")
end

[fig3,ax3] = makePlot("$\eta_{comp}$ (CPU-hr/s)","",[11 1],[1 1 5 3]);
if normType == 2
    ylabel(ax3,"$L_2(u)/U_{lid}$")
elseif normType == Inf
    ylabel(ax3,"$L_\infty(u)/U_{lid}$")
else
    error("err")
end

xscale(ax1,'log'); xscale(ax2,'log'); xscale(ax3,'log');
yscale(ax1,'log'); yscale(ax2,'log'); yscale(ax3,'log');

for s = 1:length(upwindStrings)
    for k = 1:length(NArr)
        load(upwindStrings(s) + "/N"+num2str(NArr(k))+".mat","I","J","w","tRun","tSave");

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

        u_mid = U(2:J+1,I/2+1).';
        v_mid = V(J/2+1,2:I+1);

        UPlot(k,:) = interp1([0,y,Ly],[0,u_mid,U_lid],yPlot,'spline');

        VPlot(k,:) = interp1([0,x,Lx],[0,v_mid,0],xPlot,'spline');

        errNormU(k) = norm(UPlot(k,:)'-U_exp,normType);
        errNormV(k) = norm(VPlot(k,:)'-V_exp,normType);
        eta_comp(k) = CPUs*tRun/max(tSave)

    end

    plot(ax1,dxArr,errNormU,'-o','color',colors(s,:),'linewidth',1.5,'markerfacecolor',colors(s,:))
    plot(ax2,dxArr,errNormV,'-o','color',colors(s,:),'linewidth',1.5,'markerfacecolor',colors(s,:))
    plot(ax3,eta_comp/3600,errNormU,'-o','color',colors(s,:),'linewidth',1.5,'markerfacecolor',colors(s,:))
end
ylimit = [1e-4 1e0];
xlimit = [1e-2 2e-1];
p = 1; A = ylimit(2)/xlimit(2)^p;
plot(ax1,xlimit,A*xlimit.^p,'k:','linewidth',1.5)
plot(ax2,xlimit,A*xlimit.^p,'k:','linewidth',1.5)
p = 2; A = ylimit(2)/xlimit(2)^p;
plot(ax1,xlimit,A*xlimit.^p,'k-.','linewidth',1.5)
plot(ax2,xlimit,A*xlimit.^p,'k-.','linewidth',1.5)
p = 3; A = ylimit(2)/xlimit(2)^p;
plot(ax1,xlimit,A*xlimit.^p,'k--','linewidth',1.5)
plot(ax2,xlimit,A*xlimit.^p,'k--','linewidth',1.5)
p = 4; A = ylimit(2)/xlimit(2)^p;
plot(ax1,xlimit,A*xlimit.^p,'k-','linewidth',1.5)
plot(ax2,xlimit,A*xlimit.^p,'k-','linewidth',1.5)

xlim(ax1,xlimit)
ylim(ax1,ylimit)
yticks(ax1,[1e-5 1e-4 1e-3 1e-2 1e-1 1e0])
xlim(ax2,xlimit)
ylim(ax2,ylimit)
yticks(ax2,[1e-5 1e-4 1e-3 1e-2 1e-1 1e0])
xlim(ax3,[1e-7 1e-1])
ylim(ax3,ylimit)
xticks(ax3,[1e-7 1e-5 1e-3 1e-1])
yticks(ax3,[1e-5 1e-4 1e-3 1e-2 1e-1 1e0])
% legend(ax1,"UP1","UP2","BUP4","COMPACT4","$\mathcal{O}(\Delta x)$","$\mathcal{O}(\Delta x^2)$","$\mathcal{O}(\Delta x^3)$","$\mathcal{O}(\Delta x^4)$",'interpreter','latex','location','eastoutside')
legend(ax2,"UP1","UP2","BUP4","COMPACT4","$\mathcal{O}(\Delta x)$","$\mathcal{O}(\Delta x^2)$","$\mathcal{O}(\Delta x^3)$","$\mathcal{O}(\Delta x^4)$",'interpreter','latex','location','eastoutside')
legend(ax3,"UP1","UP2","BUP4","COMPACT4",'interpreter','latex','location','northeastoutside')

if normType ==2
    exportgraphics(fig1,"figures/L2U.pdf",Resolution=300);
    exportgraphics(fig2,"figures/L2V.pdf",Resolution=300);
    exportgraphics(fig3,"figures/L2U_vs_eta.pdf",Resolution=300);
else
    exportgraphics(fig1,"figures/LInfU.pdf",Resolution=300);
    exportgraphics(fig2,"figures/LInfV.pdf",Resolution=300);
    exportgraphics(fig3,"figures/LInfU_vs_eta.pdf",Resolution=300);
end

function [fig,ax] = makePlot(xlab,ylab,position,positionAx)
if length(positionAx) == 4
    fig = figure('units','inches','position',[position(1) position(2) positionAx(3)+2 positionAx(4)+2]);
    ax = axes(fig,'units','inches','position',positionAx)
else
    fig = figure('units','inches','position',[position(1) position(2) 6 5])
    ax = axes(fig,'units','inches','position',[1 1 3.345 3])
end
xlabel(ax,xlab,'interpreter','latex')
ylabel(ax,ylab,'interpreter','latex')
box(ax,'on')
hold(ax,'on')
set(ax,'linewidth',1.5)
set(ax,'fontsize',16)
set(ax,'FontName','Times New Roman')
end