clear;
clc;
close all;

%% Run both schemes

first = lid_driven_piso_ups(1);
second = lid_driven_piso_ups(2);

[X,Y] = meshgrid(first.x,first.y);

smax = max([first.speed(:); second.speed(:)]);
levels = linspace(0,smax,26);

%% Velocity fields

figure;

subplot(2,2,1);
contourf(X,Y,first.speed,levels,'LineStyle','none');
hold on;
quiver(X(1:2:end,1:2:end),Y(1:2:end,1:2:end),first.Uc(1:2:end,1:2:end),first.Vc(1:2:end,1:2:end),'k');
colorbar;
clim([0,smax]);
axis equal tight;
xlabel('x');
ylabel('y');
title('First-order upwind: speed');

subplot(2,2,2);
contourf(X,Y,second.speed,levels,'LineStyle','none');
hold on;
quiver(X(1:2:end,1:2:end),Y(1:2:end,1:2:end),second.Uc(1:2:end,1:2:end),second.Vc(1:2:end,1:2:end),'k');
colorbar;
clim([0,smax]);
axis equal tight;
xlabel('x');
ylabel('y');
title('Second-order upwind: speed');

subplot(2,2,3);
streamslice(X,Y,first.Uc,first.Vc);
axis equal;
xlim([0,first.x_mid(end)]);
ylim([0,first.y_mid(end)]);
xlabel('x');
ylabel('y');
title('First-order upwind: streamlines');

subplot(2,2,4);
streamslice(X,Y,second.Uc,second.Vc);
axis equal;
xlim([0,second.x_mid(end)]);
ylim([0,second.y_mid(end)]);
xlabel('x');
ylabel('y');
title('Second-order upwind: streamlines');

sgtitle(sprintf('Lid-driven cavity: Re = %g, t = %g',first.Re,first.T));

%% Centerline profiles and continuity

figure;

subplot(2,2,1);
plot(first.u_mid,first.y_mid,'b-','LineWidth',1.3);
hold on;
plot(second.u_mid,second.y_mid,'r--','LineWidth',1.3);
xlabel('Horizontal velocity u');
ylabel('y');
title('Vertical centerline');
legend('First-order','Second-order','Location','best');
grid on;

subplot(2,2,2);
plot(first.x_mid,first.v_mid,'b-','LineWidth',1.3);
hold on;
plot(second.x_mid,second.v_mid,'r--','LineWidth',1.3);
xlabel('x');
ylabel('Vertical velocity v');
title('Horizontal centerline');
legend('First-order','Second-order','Location','best');
grid on;

subplot(2,2,[3 4]);
semilogy(first.time,max(first.divergence_history,eps), ...
    'b-');
hold on;
semilogy(second.time,max(second.divergence_history,eps), ...
    'r--');
xlabel('Time');
ylabel('Maximum absolute divergence');
title('Continuity check');
legend('First-order','Second-order','Location','best');
grid on;

%% Final residuals

fprintf('First-order:  divergence = %.3e, momentum residual = %.3e\n', ...
    first.final_divergence,first.momentum_residual);

fprintf('Second-order: divergence = %.3e, momentum residual = %.3e\n', ...
    second.final_divergence,second.momentum_residual);