close all
clear all
clc

[fig1,ax1] = makePlot("$t$ (s)","$||U^{n}-U^{n-1}||_\infty/U_{lid}$",[1 1],[]);
yscale(ax1,'log')
[fig2,ax2] = makePlot("$t$ (s)","$||V^{n}-V^{n-1}||_\infty/U_{lid}$",[1 1],[]);
yscale(ax2,'log')
colors = parula(4);

load("UP1/N64.mat")
plot(ax1, tSave,relUNormInf,'-','color',colors(1,:),'linewidth',1.5)
plot(ax2, tSave,relVNormInf,'-','color',colors(1,:),'linewidth',1.5)
load("UP2/N64.mat")
plot(ax1, tSave,relUNormInf,'-','color',colors(2,:),'linewidth',1.5)
plot(ax2, tSave,relVNormInf,'-','color',colors(2,:),'linewidth',1.5)
load("BUP4/N64.mat")
plot(ax1, tSave,relUNormInf,'-','color',colors(3,:),'linewidth',1.5)
plot(ax2, tSave,relVNormInf,'-','color',colors(3,:),'linewidth',1.5)
load("COMPACT4/N64.mat")
plot(ax1, tSave,relUNormInf,'-','color',colors(4,:),'linewidth',1.5)
plot(ax2, tSave,relVNormInf,'-','color',colors(4,:),'linewidth',1.5)

legend(ax1,"UP1","UP2","BUP4","COMPACT4",'location','northeast','interpreter','latex')
legend(ax2,"UP1","UP2","BUP4","COMPACT4",'location','northeast','interpreter','latex')

xlim(ax1,[0 100])
xlim(ax2,[0 100])

exportgraphics(fig1,"figures/steadyU.pdf",Resolution=300)
exportgraphics(fig2,"figures/steadyV.pdf",Resolution=300)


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