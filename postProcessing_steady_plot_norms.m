close all
clear all
clc
[fig,ax1] = makePlot("$t$ (s)","$||U^k-U^{k-1}||_{\infty}/\Delta t$ (m/s$^2$)",[1 1],[]);
xscale(ax1,'linear')
yscale(ax1,'log')
[fig,ax2] = makePlot("$t$ (s)","$||U^k-U^{k-1}||_{\infty}/\Delta t$ (m/s$^2$)",[6 1],[]);
xscale(ax2,'linear')
yscale(ax2,'log')
[fig,ax3] = makePlot("$t$ (s)","$E$ (J/m)",[11 1],[]);
xscale(ax3,'linear')
yscale(ax3,'linear')

colors = parula(6);

load("N5.mat")
plot(ax1,tSave(2:end),relUNormInf(2:end),'-','color',colors(1,:),'linewidth',1)
plot(ax2,tSave(2:end),relVNormInf(2:end),'-','color',colors(1,:),'linewidth',1)
plot(ax3,tSave(2:end),totalEnergy(2:end),'-','color',colors(1,:),'linewidth',1)
%
load("N10.mat")
plot(ax1,tSave(2:end),relUNormInf(2:end),'-','color',colors(2,:),'linewidth',1)
plot(ax2,tSave(2:end),relVNormInf(2:end),'-','color',colors(2,:),'linewidth',1)
plot(ax3,tSave(2:end),totalEnergy(2:end),'-','color',colors(2,:),'linewidth',1)
%
load("N20.mat")
plot(ax1,tSave(2:end),relUNormInf(2:end),'-','color',colors(3,:),'linewidth',1)
plot(ax2,tSave(2:end),relVNormInf(2:end),'-','color',colors(3,:),'linewidth',1)
plot(ax3,tSave(2:end),totalEnergy(2:end),'-','color',colors(3,:),'linewidth',1.)
%
load("N40.mat")
plot(ax1,tSave(2:end),relUNormInf(2:end),'-','color',colors(4,:),'linewidth',1.)
plot(ax2,tSave(2:end),relVNormInf(2:end),'-','color',colors(4,:),'linewidth',1.)
plot(ax3,tSave(2:end),totalEnergy(2:end),'-','color',colors(4,:),'linewidth',1.)
%
load("N80.mat")
plot(ax1,tSave(2:end),relUNormInf(2:end),'-','color',colors(5,:),'linewidth',1.)
plot(ax2,tSave(2:end),relVNormInf(2:end),'-','color',colors(5,:),'linewidth',1.)
plot(ax3,tSave(2:end),totalEnergy(2:end),'-','color',colors(5,:),'linewidth',1.)
%
load("N160.mat")
plot(ax1,tSave(2:end),relUNormInf(2:end),'-','color',colors(6,:),'linewidth',1.)
plot(ax2,tSave(2:end),relVNormInf(2:end),'-','color',colors(6,:),'linewidth',1.)
plot(ax3,tSave(2:end),totalEnergy(2:end),'-','color',colors(6,:),'linewidth',1.)


legend(ax1,"$N=5$","$N=10$","$N=20$","$N=40$","$N=80$","$N=160$",'interpreter','latex')
legend(ax2,"$N=5$","$N=10$","$N=20$","$N=40$","$N=80$","$N=160$",'interpreter','latex')
legend(ax3,"$N=5$","$N=10$","$N=20$","$N=40$","$N=80$","$N=160$",'interpreter','latex')

function [fig, ax] = makePlot(xLabelText,yLabelText,position,positionAx)
if length(positionAx) == 2
    fig = figure('units','inches','position',[position(1) position(2) positionAx(1)+2 positionAx(2)+2]);
    ax = axes(fig,'units','inches','Position',[1 1 positionAx(1) positionAx(2)]);
elseif length(positionAx) == 4
    fig = figure('units','inches','position',[position(1) position(2) positionAx(3)+2 positionAx(4)+2]);
    ax = axes(fig,'units','inches','Position',positionAx);
else
    fig = figure('units','inches','position',[position(1) position(2) 6 5]);
    ax = axes(fig,'units','inches','Position',[1 1 3.345 3]);
end
box(ax,'on')
hold(ax,'on')
set(ax,'linewidth',1.5)
set(ax,'fontsize',16)
xlabel(ax, xLabelText,'interpreter','latex')
ylabel(ax, yLabelText,'interpreter','latex')
end