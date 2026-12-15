function result = lid_driven_piso_ups(upwind_order)

% Default: second-order upwind.
if nargin < 1
    upwind_order = 2;
end

if upwind_order ~= 1 && upwind_order ~= 2
    error('Choose upwind_order = 1 or 2.');
end

%% Parameters

Lx = 1;
Ly = 1;
I = 40;
J = 40;

rho = 1;
U_lid = 1;
Re = 100;
nu = U_lid*Lx/Re;

dx = Lx/I;
dy = Ly/J;

dt = 0.001;
T_final = 50;
nsteps = round(T_final/dt);
dt = T_final/nsteps;

nCorrectors = 2;

%% Staggered grid

U = zeros(J+2,I+1);
V = zeros(J+1,I+2);

Nu = J*(I-1);
Nv = (J-1)*I;
N = Nu + Nv;

idU = zeros(size(U));
idV = zeros(size(V));

idU(2:J+1,2:I) = reshape(1:Nu,J,I-1);
idV(2:J,2:I+1) = reshape(Nu+(1:Nv),J-1,I);
idP = reshape(1:I*J,J,I);

%% Momentum matrix and pressure gradient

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

                    % Tangential ghost = 2*wall velocity - interior.
                    M(q,q) = M(q,q) + a;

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

%% PISO matrices

Dinv = spdiags(1./diag(M),0,N,N);
R = M - spdiags(diag(M),0,N,N);

B = -rho*G';
L = -B*Dinv*G;

momentum_solver = decomposition(M,'chol');
pressure_solver = decomposition(L(2:end,2:end),'chol');

w = zeros(N,1);
p = zeros(I*J,1);

divergence_history = zeros(nsteps,1);

%% Time stepping

for n = 1:nsteps

    U(2:J+1,2:I) = reshape(w(1:Nu),J,I-1);
    V(2:J,2:I+1) = reshape(w(Nu+1:end),J-1,I);

    % Zero normal velocity.
    U(:,1) = 0;
    U(:,I+1) = 0;

    V(1,:) = 0;
    V(J+1,:) = 0;

    % Tangential ghost values.
    U(1,2:I) = -U(2,2:I);
    U(J+2,2:I) = 2*U_lid - U(J+1,2:I);

    V(2:J,1) = -V(2:J,2);
    V(2:J,I+2) = -V(2:J,I+1);

    %% Explicit convection

    convection = zeros(N,1);

    % Horizontal momentum.
    for i = 2:I
        for j = 2:J+1

            u_here = U(j,i);

            v_here = (V(j-1,i) + V(j,i) + V(j-1,i+1) + V(j,i+1))/4;

            [ux,uy] = upwind_derivatives(U,j,i,u_here,v_here,dx,dy,upwind_order);

            convection(idU(j,i)) = u_here*ux + v_here*uy;
        end
    end

    % Vertical momentum.
    for i = 2:I+1
        for j = 2:J

            u_here = (U(j,i-1) + U(j,i) + U(j+1,i-1) + U(j+1,i))/4;

            v_here = V(j,i);

            [vx,vy] = upwind_derivatives(V,j,i,u_here,v_here,dx,dy,upwind_order);

            convection(idV(j,i)) = u_here*vx + v_here*vy;
        end
    end

    %% Momentum predictor

    b = w/dt - convection + wall_rhs;
    w = momentum_solver\(b - G*p);

    %% PISO corrections

    for correction = 1:nCorrectors

        H = b - R*w;
        w_hat = Dinv*H;

        pressure_rhs = -B*w_hat;

        p(1) = 0;
        p(2:end) = pressure_solver\pressure_rhs(2:end);

        w = w_hat - Dinv*(G*p);

    end

    divergence_history(n) = norm(B*w,Inf);

    if any(~isfinite(w))
        error('Nonfinite velocity: reduce dt and rerun.');
    end

end

%% Final fields

U(2:J+1,2:I) = reshape(w(1:Nu),J,I-1);
V(2:J,2:I+1) = reshape(w(Nu+1:end),J-1,I);

U(1,2:I) = -U(2,2:I);
U(J+2,2:I) = 2*U_lid - U(J+1,2:I);

V(2:J,1) = -V(2:J,2);
V(2:J,I+2) = -V(2:J,I+1);

P = reshape(p,J,I);

% Velocities at cell centers.
Uc = (U(2:J+1,1:I) + U(2:J+1,2:I+1))/2;
Vc = (V(1:J,2:I+1) + V(2:J+1,2:I+1))/2;

x = ((1:I)-0.5)*dx;
y = ((1:J)-0.5)*dy;
[X,Y] = meshgrid(x,y);

% Centerline profiles.
u_mid = interp2(X,Y,Uc,(Lx/2)*ones(size(y)),y);
v_mid = interp2(X,Y,Vc,x,(Ly/2)*ones(size(x)));

%% Return results

result.order = upwind_order;
result.Re = Re;
result.T = nsteps*dt;

result.x = x;
result.y = y;
result.U = U;
result.V = V;
result.P = P;
result.Uc = Uc;
result.Vc = Vc;

result.speed = sqrt(Uc.^2 + Vc.^2);
result.P_plot = P - mean(P(:));

result.u_mid = [0,u_mid,U_lid];
result.y_mid = [0,y,Ly];

result.v_mid = [0,v_mid,0];
result.x_mid = [0,x,Lx];

result.time = (1:nsteps)'*dt;
result.divergence_history = divergence_history;
result.final_divergence = norm(B*w,Inf);
result.momentum_residual = norm(M*w + G*p - b,Inf);

end

%% Upwind derivatives

function [qx,qy] = upwind_derivatives(Q,j,i,a,b,dx,dy,order)

[nr,nc] = size(Q);

if order == 1

    % First-order upwind.
    if a >= 0
        qx = (Q(j,i) - Q(j,i-1))/dx;
    else
        qx = (Q(j,i+1) - Q(j,i))/dx;
    end

    if b >= 0
        qy = (Q(j,i) - Q(j-1,i))/dy;
    else
        qy = (Q(j+1,i) - Q(j,i))/dy;
    end

else

    % Second-order upwind with centered wall closures.
    if a >= 0 && i >= 3
        qx = (3*Q(j,i) - 4*Q(j,i-1) + Q(j,i-2))/(2*dx);
    elseif a < 0 && i <= nc-2
        qx = (-3*Q(j,i) + 4*Q(j,i+1) - Q(j,i+2))/(2*dx);
    else
        qx = (Q(j,i+1) - Q(j,i-1))/(2*dx);
    end

    if b >= 0 && j >= 3
        qy = (3*Q(j,i) - 4*Q(j-1,i) + Q(j-2,i))/(2*dy);
    elseif b < 0 && j <= nr-2
        qy = (-3*Q(j,i) + 4*Q(j+1,i) - Q(j+2,i))/(2*dy);
    else
        qy = (Q(j+1,i) - Q(j-1,i))/(2*dy);
    end
end
end