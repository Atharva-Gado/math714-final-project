close all
clear all
clc

load("COMPACT4/N32.mat")

Lx = 1;
Ly = 2;
dx = Lx/I;
dy = Ly/J;
Nu = J*(I-1);
Nv = (J-1)*I;
U_lid = 1;
Re = 100;

U = zeros(J,I+1);
V = zeros(J+1,I);
U(:,2:I) = reshape(w(1:Nu),J,I-1);
V(2:J,:) = reshape(w(Nu+1:end),J-1,I);
U(:,1) = 0;
U(:,end) = 0;
V(1,:) = 0;
V(end,:) = 0;
P = reshape(p,J,I);

% Cell-centered velocities for plotting
Uc = (U(:,1:I)+U(:,2:I+1))/2;
Vc = (V(1:J,:)+V(2:J+1,:))/2;
x = ((1:I)-0.5)*dx;
y = ((1:J)-0.5)*dy;
[X,Y] = meshgrid(x,y);
speed = sqrt(Uc.^2+Vc.^2);
% Subtract the arbitrary pressure offset for visualization.
P_plot = P-mean(P(:));
% Velocity magnitude and direction
[fig,ax] = makePlot("$x$","$y$",[1 1],[1 1 3.345 10]);
contourf(ax,X,Y,speed,25,'LineStyle','none');
quiver(ax,X(1:2:end,1:2:end),Y(1:2:end,1:2:end),Uc(1:2:end,1:2:end),Vc(1:2:end,1:2:end),2,'k');
cb = colorbar;
title(cb,'$|\mathbf{u}|/U_{lid}$','Interpreter','latex');axis equal;
clim([0 1]);
xlim([0 Lx])
ylim([0 Ly])
axis equal
exportgraphics(fig,"figures/COMPACT_velocityField.pdf",Resolution=300)

% Streamlines of the final velocity field

[fig,ax] = makePlot("$x$","$y$",[1 1],[1 1 3.345 10]);

s=streamslice(X,Y,Uc,Vc);

axis equal;
xlim([0,Lx]);
ylim([0,Ly]);
set(s,'LineWidth',1.5,'Color','k');

exportgraphics(fig,"figures/COMPACT_streamlines.pdf",Resolution=300)

% Pressure distribution

[fig,ax] = makePlot("$x$","$y$",[1 1],[1 1 3.345 10]);

contourf(X,Y,P_plot-min(P_plot,[],'all'),25,'LineStyle','none');

cb = colorbar;
clim([0 1.4]);
title(cb,'$p/(\rho U_{lid}^2)$','Interpreter','latex');
axis equal;
xlim([0,Lx]);
ylim([0,Ly]);
exportgraphics(fig,"figures/COMPACT_pressure.pdf",Resolution=300)