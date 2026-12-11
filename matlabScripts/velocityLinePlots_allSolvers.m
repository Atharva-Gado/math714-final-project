%% Run this in one of the Reynolds number folders where all the solvers are
%% DNS data from Maarchi
close all
clear all
clc
data = readmatrix("DNS_Marchi.csv");
U_exp = data(1:15,4); %columns are Re=0.01, Re=10, Re=100, Re=400, Re=400
V_exp = data(16:end,4); %   columns are Re=0.01, Re=10, Re=100, Re=400, Re=400

xPlot = 0.0625:0.0625:0.9375; xPlot=xPlot';
yPlot = xPlot;

U_lid = 1;
Lx = 1;
Ly = 1;

upwindStrings = ["UP1","UP2","BUP4","COMPACT4"];
NArr = [8 16 32 64];
colors = parula(length(NArr));
UPlot = zeros(length(NArr),length(xPlot));
VPlot = zeros(length(NArr),length(xPlot));

for s = 1:length(upwindStrings)
    for k = 1:length(NArr)
        load(upwindStrings(s) + "/N"+num2str(NArr(k))+".mat","I","J","w");
    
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
    end
    
    [fig1,ax1] = makePlot("$y/L_y$","$u/U_{lid}$",[1 1],[])
    for k=1:length(NArr)
        plot(ax1,yPlot,UPlot(k,:),'linewidth',1.5,'color',colors(k,:))
    end
    ylim(ax1,[-0.4 0.6])
    plot(ax1,yPlot,U_exp,'k--','linewidth',2.5)
    % legend(ax1,"$N=8$","$N=16$","$N=32$","$N=64$","DNS",'interpreter','latex','location','northwest')
    
    [fig2,ax2] = makePlot("$x/L_x$","$v/U_{lid}$",[6 1],[])
    for k=1:length(NArr)
        plot(ax2,xPlot,VPlot(k,:),'linewidth',1.5,'color',colors(k,:))
    end
    plot(ax2,xPlot,V_exp,'k--','linewidth',2.5)
    % legend(ax2,"$N=8$","$N=16$","$N=32$","$N=64$","DNS",'interpreter','latex','location','southwest')

    exportgraphics(fig1,upwindStrings(s) + "/figures/U_simVsDNS.pdf",Resolution=300)
    exportgraphics(fig2,upwindStrings(s) + "/figures/V_simVsDNS.pdf",Resolution=300)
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