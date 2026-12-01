clear; clc; close all;

% Parameters

Lx = 1;
Ly = 1;
iArr = [5 10 20 40 80 160]
jArr = [5 10 20 40 80 160]
for kkk=1:length(iArr)
    I = iArr(kkk);
    J = jArr(kkk);
    rho = 1;
    U_lid = 1;
    Re = 100;
    nu = U_lid*Lx/Re;
    dx = Lx/I;
    dy = Ly/J;
    dt = 1e-10;    %% first time step
    Co = 0.5;
    dt_orig = Co*dx/U_lid;
    T_final = 100;
    % nsteps = round(T_final/dt);
    % dt = T_final/nsteps;
    nSave = 500;  % add save time steps
    tSave = linspace(0,T_final,nSave+1);
    maxCorrectors = 100;  %% number of pressure corrections
    tol = 1e-10;
    relTol = 1e-10;
    % Staggered grid

    U = zeros(J+2,I+1);             %U : vertical faces
    V = zeros(J+1,I+2);             %V:horizontal faces
    P = zeros(J,I);                 %P: cell centers

    % Number the interior velocity and pressure unknowns.
    Nu = J*(I-1);
    Nv = (J-1)*I;
    N = Nu+Nv;

    idU = zeros(size(U));
    idV = zeros(size(V));

    idU(2:J+1,2:I) = reshape(1:Nu,J,I-1);
    idV(2:J,2:I+1) = reshape(Nu+(1:Nv),J-1,I);

    idP = reshape(1:I*J,J,I);

    % Momentum matrix and pressure gradient

    % Discrete momentum equation: M*w = b-G*p.
    % w contains interior U values followed by interior V values.

    M = spalloc(N,N,5*N);
    G = spalloc(N,I*J,2*N);

    wall_rhs = zeros(N,1);

    for component = 1:2
        if component == 1
            ids = idU;
        else
            ids = idV;
        end
        [nr,nc] = size(ids);
        for i = 2:nc-1
            for j = 2:nr-1
                q = ids(j,i);
                M(q,q) = 1/dt + 2*nu/dx^2 + 2*nu/dy^2;
                neighbors = [ids(j,i-1), ids(j,i+1), ids(j-1,i), ids(j+1,i)];
                coefficients = [nu/dx^2, nu/dx^2, nu/dy^2, nu/dy^2];
                for side = 1:4
                    a = coefficients(side);
                    neighbor = neighbors(side);
                    if neighbor > 0
                        M(q,neighbor) = -a;
                    elseif (component == 1 && side >= 3) || (component == 2 && side <= 2)
                        % Tangential wall ghost:
                        % ghost = 2*wall_velocity - interior.
                        M(q,q) = M(q,q)+a;
                        % Moving top wall.
                        if component == 1 && side == 4
                            wall_rhs(q) = 2*a*U_lid;
                        end
                    end
                end
                if component == 1
                    G(q,idP(j-1,i)) = 1/(rho*dx);
                    G(q,idP(j-1,i-1)) = -1/(rho*dx);
                else
                    G(q,idP(j,i-1)) = 1/(rho*dy);
                    G(q,idP(j-1,i-1)) = -1/(rho*dy);
                end
            end
        end
    end

    % PISO matrices

    Identity = speye(N);
    K = M-Identity/dt;
    R = K-spdiags(diag(K),0,N,N);
    B = -rho*G';

    % Dinv = spdiags(1./diag(M),0,N,N);
    %
    % % Off-diagonal momentum coefficients.
    % R = M-spdiags(diag(M),0,N,N);
    %
    % % Discrete divergence for this uniform staggered grid.
    % B = -rho*G';
    %
    % % Pressure-equation matrix.
    % L = -B*Dinv*G;
    %
    % % Factor constant matrices once.
    % momentum_solver = decomposition(M,'chol');
    %
    % % Fix the first pressure value to zero.
    % pressure_solver = decomposition(L(2:end,2:end),'chol');

    w = zeros(N,1);
    p = zeros(I*J,1);

    % divergence_history = zeros(nsteps,1);

    % Time stepping
    t=0;
    relUNormInf = zeros(nSave+1,1);
    relVNormInf = zeros(nSave+1,1);
    relUNorm2 = zeros(nSave+1,1);
    relVNorm2 = zeros(nSave+1,1);
    totalEnergy = zeros(nSave+1,1);
    saved = 1;
    correction = 0;
    dt_prev = NaN;
    while t<T_final+(tSave(2)-tSave(1))
        if saved <= nSave && abs(t-tSave(saved+1))<1e-10

            Uk(2:J+1,2:I) = reshape(w(1:Nu),J,I-1);
            Vk(2:J,2:I+1) = reshape(w(Nu+1:end),J-1,I);
            Ukm1(2:J+1,2:I) = reshape(w_km1(1:Nu),J,I-1);
            Vkm1(2:J,2:I+1) = reshape(w_km1(Nu+1:end),J-1,I);

            Uc = (U(2:J+1,1:I)+U(2:J+1,2:I+1))/2;
            Vc = (V(1:J,2:I+1)+V(2:J+1,2:I+1))/2;

            totalEnergy(saved+1) = 1/2*rho*sum(Uc(:).^2 + Vc(:).^2)*(dx*dy);

            relUNormInf(saved+1) = norm(Uk(:)-Ukm1(:),Inf)/dt;
            relVNormInf(saved+1) = norm(Vk(:)-Vkm1(:),Inf)/dt;
            relUNorm2(saved+1) = norm(Uk(:)-Ukm1(:),2)/dt;
            relVNorm2(saved+1) = norm(Vk(:)-Vkm1(:),2)/dt;
            saved = saved+1;
            fprintf("t=%.2f, dt=%.3e, %d pressure corrections\n",t,dt, correction)
        end

        if t~=0
            w_km1 = w;
        end
        % Put the velocity vector back onto the staggered grid.
        U(2:J+1,2:I) = reshape(w(1:Nu),J,I-1);
        V(2:J,2:I+1) = reshape(w(Nu+1:end),J-1,I);

        % Wall conditions

        % Zero normal velocity.
        U(:,1) = 0;
        U(:,I+1) = 0;

        V(1,:) = 0;
        V(J+1,:) = 0;

        % Tangential ghost values.
        U(1,2:I) = -U(2,2:I);
        U(J+2,2:I) = 2*U_lid-U(J+1,2:I);

        V(2:J,1) = -V(2:J,2);
        V(2:J,I+2) = -V(2:J,I+1);

        % dynamic time stepping
        UMax = max(U_lid,max(abs(U(2:J+1,1:I+1)),[],'all'));
        VMax = max(abs(V(1:J+1,2:I+1)),[],'all');
        if t==0
            dt = dt_orig;
        else
            dt = min(dx,dy)*Co/max(UMax,VMax);
        end
        if saved < nSave && (tSave(saved+1)-t)<dt
            dt = tSave(saved+1)-t;
        end
        t = t+dt;

        if isnan(dt_prev) || dt~=dt_prev
            %M matrix and solvers
            M = K+Identity/dt;
            Dinv = spdiags(1./diag(M),0,N,N);
            L = -B*Dinv*G;
            momentum_solver = decomposition(M,'chol');
            pressure_solver = decomposition(L(2:end,2:end),'chol');
            dt_prev = dt;
        end
        % Explicit second-order upwind convection

        convection = zeros(N,1);

        % Horizontal momentum.
        for i = 2:I
            for j = 2:J+1
                u_here = U(j,i);
                % Interpolate vertical velocity to the U location.
                v_here = (V(j-1,i)+V(j,i) + V(j-1,i+1)+V(j,i+1))/4;
                [ux,uy] = upwind_derivatives(U,j,i,u_here,v_here,dx,dy);
                convection(idU(j,i)) = u_here*ux+v_here*uy;
            end
        end

        % Vertical momentum.
        for i = 2:I+1
            for j = 2:J
                % Interpolate horizontal velocity to the V location.
                u_here = (U(j,i-1)+U(j,i) + U(j+1,i-1)+U(j+1,i))/4;
                v_here = V(j,i);
                [vx,vy] = upwind_derivatives(V,j,i,u_here,v_here,dx,dy);
                convection(idV(j,i)) = u_here*vx+v_here*vy;
            end
        end

        % Momentum predictor
        b = w/dt-convection+wall_rhs;
        % Implicit diffusion with the previous pressure.
        w = momentum_solver\(b-G*p);
        % PISO pressure-velocity corrections
        % momErr0 = norm(M*w + G*p - b,inf);
        for correction = 1:maxCorrectors
            % Update neighboring-velocity contributions.
            H = b-R*w;
            w_hat = Dinv*H;
            pressure_rhs = -B*w_hat;
            % Pressure reference.
            p(1) = 0;
            % Solve the pressure equation.
            p(2:end) = pressure_solver\pressure_rhs(2:end);
            % Correct velocity.
            w = w_hat-Dinv*(G*p);

            momErr = norm(M*w + G*p - b,inf);
            % momErrRel = momErr/max(momErr0,eps);
            if correction >= 2 && (momErr < tol)
                break
            end
        end

        % Continuity check
        % divergence_history(n) = norm(B*w,Inf);
        if any(~isfinite(w))
            error('Nonfinite velocity: reduce dt and rerun.');
        end

    end
    x = ((1:I)-0.5)*dx;
    y = ((1:J)-0.5)*dy;
    save("N"+num2str(I)+".mat","relUNormInf","relUNorm2","relVNormInf","relVNorm2","tSave","totalEnergy","w","J","I","p")
end
%% Final staggered fields

U(2:J+1,2:I) = reshape(w(1:Nu),J,I-1);
V(2:J,2:I+1) = reshape(w(Nu+1:end),J-1,I);

U(1,2:I) = -U(2,2:I);
U(J+2,2:I) = 2*U_lid-U(J+1,2:I);

V(2:J,1) = -V(2:J,2);
V(2:J,I+2) = -V(2:J,I+1);

P = reshape(p,J,I);

%% Cell-centered velocities for plotting

Uc = (U(2:J+1,1:I)+U(2:J+1,2:I+1))/2;
Vc = (V(1:J,2:I+1)+V(2:J+1,2:I+1))/2;

x = ((1:I)-0.5)*dx;
y = ((1:J)-0.5)*dy;

[X,Y] = meshgrid(x,y);

speed = sqrt(Uc.^2+Vc.^2);

% Subtract the arbitrary pressure offset for visualization.
P_plot = P-mean(P(:));

%% Flow visualization

figure;

% Velocity magnitude and direction.
subplot(2,2,1);

contourf(X,Y,speed,25,'LineStyle','none');
hold on;

quiver(X(1:2:end,1:2:end),Y(1:2:end,1:2:end), ...
    Uc(1:2:end,1:2:end),Vc(1:2:end,1:2:end),'k');

colorbar;
axis equal tight;

xlabel('x');
ylabel('y');
title('Velocity magnitude and direction');

% Streamlines of the final velocity field.
subplot(2,2,2);

streamslice(X,Y,Uc,Vc);

axis equal;
xlim([0,Lx]);
ylim([0,Ly]);

xlabel('x');
ylabel('y');
title('Streamlines');

% Pressure distribution.
subplot(2,2,3);

contourf(X,Y,P_plot,25,'LineStyle','none');

colorbar;
axis equal tight;

xlabel('x');
ylabel('y');
title('Pressure relative to its spatial mean');

% Incompressibility history.
subplot(2,2,4);

time = (1:nsteps)*dt;

semilogy(time,max(divergence_history,eps),'b-');

grid on;

xlabel('Time');
ylabel('Maximum absolute divergence');
title('Continuity check');

sgtitle(sprintf('Lid-driven cavity: Re = %g, t = %.3f', ...
    Re,nsteps*dt));

%% Centerline velocity profiles

% Interpolate to the actual geometric centerlines.
u_mid = interp2(X,Y,Uc,(Lx/2)*ones(size(y)),y);
v_mid = interp2(X,Y,Vc,x,(Ly/2)*ones(size(x)));

figure;

% Horizontal velocity along the vertical centerline.
subplot(1,2,1);

plot([0,u_mid,U_lid],[0,y,Ly],'b-o');
xline(0,'k:');

grid on;

xlabel('Horizontal velocity u');
ylabel('y');
title('Vertical centerline: x = Lx/2');

% Vertical velocity along the horizontal centerline.
subplot(1,2,2);

plot([0,x,Lx],[0,v_mid,0],'r-o');
yline(0,'k:');

grid on;

xlabel('x');
ylabel('Vertical velocity v');
title('Horizontal centerline: y = Ly/2');

%% Final residuals

final_divergence = norm(B*w,Inf)
momentum_residual = norm(M*w+G*p-b,Inf)

%% Second-order upwind derivatives

function [qx,qy] = upwind_derivatives(Q,j,i,a,b,dx,dy)
[nr,nc] = size(Q);
% Derivative in the x direction.
if a >= 0 && i >= 3
    qx = (3*Q(j,i)-4*Q(j,i-1)+Q(j,i-2))/(2*dx);
elseif a < 0 && i <= nc-2
    qx = (-3*Q(j,i)+4*Q(j,i+1)-Q(j,i+2))/(2*dx);
else
    % Centered wall closure when two upstream values are unavailable.
    qx = (Q(j,i+1)-Q(j,i-1))/(2*dx);
end
% Derivative in the y direction.
if b >= 0 && j >= 3
    qy = (3*Q(j,i)-4*Q(j-1,i)+Q(j-2,i))/(2*dy);
elseif b < 0 && j <= nr-2
    qy = (-3*Q(j,i)+4*Q(j+1,i)-Q(j+2,i))/(2*dy);
else
    qy = (Q(j+1,i)-Q(j-1,i))/(2*dy);
end
end