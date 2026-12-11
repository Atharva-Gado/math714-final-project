close all
clear
clc

% Parameters
Re = 100;  %Reynolds numbers to test, Re=100, 400, and 1000
T_final = 100;  %Final time steps for Re=100, 400 and 1000 is t_final = 100, 200, and 650

upwindStrings = ["UP1","UP2","BUP4","COMPACT4"];
Lx = 1;
Ly = 1;
rho = 1;
U_lid = 1;
nu = U_lid*Lx/Re;
grids = [8 16 32 64];
Co = 0.5;
nSave = 300;
maxCorrectors = 10;
tol = 1e-10;

% Run the pressure-diffusion solver on each grid.
for s=1:length(upwindStrings)
    upwindOrder = upwindStrings(s);
    for k = 1:length(grids)
        I = grids(k);
        J = grids(k);
        dx = Lx/I;
        dy = Ly/J;
        dt = Co*dx/U_lid;
        U = zeros(J,I+1);
        V = zeros(J+1,I);
        UCorner = zeros(J+1,I+1);    %  Interpolation UV
        VCorner = zeros(J+1,I+1);
        Uk = zeros(J,I+1);
        Vk = zeros(J+1,I);
        Ukm1 = zeros(J,I+1);
        Vkm1 = zeros(J+1,I);
        Nu = J*(I-1);
        Nv = (J-1)*I;
        N = Nu + Nv;
        tSave = linspace(0,T_final,nSave+1);
        tIndSave = tSave/dt;
        tSave = unique(ceil(tIndSave)*dt);
        % Compact momentum matrix and moving-wall contribution.
        DxxU = compactD2(I+1,dx,false);
        [DyyU,WyU] = compactD2(J,dy,true);
        DxxV = compactD2(I,dx,true);
        DyyV = compactD2(J+1,dy,false);
        Lu = kron(DxxU,speye(J)) + kron(speye(I-1),DyyU);
        Lv = kron(DxxV,speye(J-1)) + kron(speye(I),DyyV);
        M = speye(N)/dt - nu*blkdiag(Lu,Lv);
        wall_rhs = zeros(N,1);
        wall_rhs(1:Nu) = nu*kron(ones(I-1,1),WyU(:,2)*U_lid);
        % Compact pressure gradient and divergence on the staggered grid.
        Gx = compactHalfDerivative(I-1,dx);
        Gy = compactHalfDerivative(J-1,dy);
        Dx = compactHalfDerivative(I,dx);
        Dy = compactHalfDerivative(J,dy);
        G = [kron(Gx,speye(J)); kron(speye(I),Gy)]/rho;
        B = [kron(Dx(:,2:I),speye(J)), kron(speye(I),Dy(:,2:J))];
        Dinv = spdiags(1./diag(M),0,N,N);
        R = M - spdiags(diag(M),0,N,N);
        L = -B*Dinv*G;
        momentum_solver = decomposition(M,'lu');
        pressure_solver = decomposition(L(2:end,2:end),'lu');
        w = zeros(N,1);
        p = zeros(I*J,1);
        % Create the fourth order interpolation matrix, used for fourth order schemes.
        if strcmp(upwindOrder,'COMPACT4') || strcmp(upwindOrder,'BUP4')
            a = ones(I-1,1);
            interpX = spdiags([a 6*a a], [-1 0 1], I-1, I-1);
            a = ones(J-1,1);
            interpY = spdiags([a 6*a a], [-1 0 1], J-1, J-1);
            interpX_solver = decomposition(interpX,'chol');
            interpY_solver = decomposition(interpY,'chol');
            UCorner = zeros(J+1,I+1);
            VCorner = zeros(J+1,I+1);
            UCorner(end,2:I) = U_lid;
            if strcmp(upwindOrder,'COMPACT4')
                D1x = compactD1(I+1,dx);
                D1y = compactD1(J+1,dy);
            elseif strcmp(upwindOrder,'BUP4')
                [DxpU, DxmU] = biasedD1(I+1,dx,false);
                [DypU, DymU] = biasedD1(J,dy,true);
                [DxpV, DxmV] = biasedD1(I,dx,true);
                [DypV, DymV] = biasedD1(J+1,dy,false);
            end

        else
            idU = @(j,i) j+(i-2)*J;
            idV = @(j,i) Nu+(j-1)+(i-1)*(J-1);
        end
        t=0;
        relUNormInf = zeros(nSave+1,1);
        relVNormInf = zeros(nSave+1,1);
        relUNorm2 = zeros(nSave+1,1);
        relVNorm2 = zeros(nSave+1,1);
        totalEnergy = zeros(nSave+1,1);
        saved = 1;
        correction = 0;
        dt_prev = NaN;
        %
        tic
        while t <= T_final
            if saved <= nSave && abs(t-tSave(saved+1))<1e-10
                Uk(:,2:I) = reshape(w(1:Nu),J,I-1);
                Vk(2:J,:) = reshape(w(Nu+1:end),J-1,I);
                Ukm1(:,2:I) = reshape(w_km1(1:Nu),J,I-1);
                Vkm1(2:J,:) = reshape(w_km1(Nu+1:end),J-1,I);
                % Uc = (U(2:J+1,1:I)+U(2:J+1,2:I+1))/2;
                % Vc = (V(1:J,2:I+1)+V(2:J+1,2:I+1))/2;
                %
                % totalEnergy(saved+1) = 1/2*rho*sum(Uc(:).^2 + Vc(:).^2)*(dx*dy);
                relUNormInf(saved+1) = norm(Uk(:)-Ukm1(:),Inf)/dt;
                relVNormInf(saved+1) = norm(Vk(:)-Vkm1(:),Inf)/dt;
                relUNorm2(saved+1) = norm(Uk(:)-Ukm1(:),2)/dt;
                relVNorm2(saved+1) = norm(Vk(:)-Vkm1(:),2)/dt;
                saved = saved+1;
                fprintf("Grid = %dx%d, t = %.2f, dt = %.3e, %d pressure corrections\n",I,J,t,dt,correction);
            end
            if t~=0
                w_km1 = w;
            end
            U(:,2:I) = reshape(w(1:Nu),J,I-1);
            V(2:J,:) = reshape(w(Nu+1:end),J-1,I);
            U(:,1)   = 0;
            U(:,end) = 0;
            V(1,:)   = 0;
            V(end,:) = 0;
            t = t+dt;
            if ~strcmp(upwindOrder,'COMPACT4') && ~strcmp(upwindOrder,'BUP4')
                convection = zeros(N,1);
                % Horizontal momentum.
                for i = 2:I
                    for j = 1:J
                        u_here = U(j,i);
                        % Interpolate vertical velocity to the U location.
                        v_here = (V(j,i-1) + V(j,i) + V(j+1,i-1) + V(j+1,i))/4;
                        [ux,uy] = upwind_derivatives(U,j,i,u_here,v_here,dx,dy,'u',upwindOrder,U_lid);
                        convection(idU(j,i)) = u_here*ux+v_here*uy;
                    end
                end
                % Vertical momentum.
                for i = 1:I
                    for j = 2:J
                        % Interpolate horizontal velocity to the V location.
                        u_here = (U(j-1,i) + U(j-1,i+1) + U(j,i) + U(j,i+1))/4;
                        v_here = V(j,i);
                        [vx,vy] = upwind_derivatives(V,j,i,u_here,v_here,dx,dy,'v',upwindOrder,U_lid);
                        convection(idV(j,i)) = u_here*vx+v_here*vy;
                    end
                end
            elseif strcmp(upwindOrder,'COMPACT4') || strcmp(upwindOrder,'BUP4')
                % Fourth-order interpolation of U        (Equation21 from paper)
                for i = 2:I
                    rhsU = 4*(U(1:J-1,i) + U(2:J,i));
                    rhsU(1) = rhsU(1) - UCorner(1,i);
                    rhsU(end) = rhsU(end) - UCorner(end,i);
                    UCorner(2:J,i) = interpY_solver\rhsU;
                end
                % Fourth-order interpolation of V
                for j = 2:J
                    rhsV = 4*(V(j,1:I-1) + V(j,2:I));
                    rhsV(1) = rhsV(1) - VCorner(j,1);
                    rhsV(end) = rhsV(end) - VCorner(j,end);
                    VCorner(j,2:I) = (interpX_solver\rhsV')';
                end
                if strcmp(upwindOrder,'COMPACT4')
                    UV = UCorner.*VCorner;     % Calculate uv at cell corners
                    % Fourth-order compact convection scheme
                    U2 = U.^2;                    % First convective term: d(u^2)/dx
                    du2_dx = U2*D1x';
                    du2_dx = du2_dx(:,2:I);

                    duv_dy = Dy*UV(:,2:I);        % Second term: d(uv)/dy
                    duv_dx = UV(2:J,:)*Dx';       % Third term: d(uv)/dx

                    V2 = V.^2;                    % Fourth term: d(v^2)/dy
                    dv2_dy = D1y*V2;
                    dv2_dy = dv2_dy(2:J,:);

                    Cu = du2_dx + duv_dy;           % Horizontal and vertical convection
                    Cv = duv_dx + dv2_dy;
                    convection = [Cu(:); Cv(:)];     % Combined convection vector
                elseif strcmp(upwindOrder,'BUP4')
                    % Fourth-order interpolation
                    v_at_U = interp4(VCorner(:,2:I));
                    u_at_V = interp4(UCorner(2:J,:)')';
                    Uw = [zeros(1,I-1); U(:,2:I); U_lid*ones(1,I-1)];
                    Vw = [zeros(J-1,1), V(2:J,:), zeros(J-1,1)];
                    Cu = zeros(J,I-1);
                    Cv = zeros(J-1,I);
                    % Horizontal
                    for i = 2:I
                        for j = 1:J
                            u_here = U(j,i);
                            v_here = v_at_U(j,i-1);
                            if u_here >= 0
                                ux = DxpU(i-1,:)*U(j,:)';
                            else
                                ux = DxmU(i-1,:)*U(j,:)';
                            end
                            if v_here >= 0
                                uy = DypU(j,:)*Uw(:,i-1);
                            else
                                uy = DymU(j,:)*Uw(:,i-1);
                            end
                            Cu(j,i-1) = u_here*ux + v_here*uy;

                        end
                    end
                    % Vertical
                    for i = 1:I
                        for j = 2:J
                            u_here = u_at_V(j-1,i);
                            v_here = V(j,i);
                            if u_here >= 0
                                vx = DxpV(i,:)*Vw(j-1,:)';
                            else
                                vx = DxmV(i,:)*Vw(j-1,:)';
                            end
                            if v_here >= 0
                                vy = DypV(j-1,:)*V(:,i);
                            else
                                vy = DymV(j-1,:)*V(:,i);
                            end
                            Cv(j-1,i) = u_here*vx + v_here*vy;
                        end
                    end

                    convection = [Cu(:); Cv(:)];
                end
            end
            b = w/dt - convection + wall_rhs;
            w = momentum_solver\(b - G*p);
            for correction = 1:maxCorrectors
                H = b - R*w;
                w_hat = Dinv*H;
                pressure_rhs = -B*w_hat;
                p(2:end) = pressure_solver\pressure_rhs(2:end);
                w = w_hat - Dinv*(G*p);
                momErr = norm(M*w + G*p - b,inf);
                if correction >= 2 && momErr < tol
                    break
                end
            end
            if any(~isfinite(w)) || ~isfinite(momErr) || momErr >= tol
                fprintf('PISO did not converge for N = %d at step %.3f \n',I,t);
            end
        end
        tRun = toc;
        U(:,2:I) = reshape(w(1:Nu),J,I-1);
        V(2:J,:) = reshape(w(Nu+1:end),J-1,I);
        x = ((1:I)-0.5)*dx;
        y = ((1:J)-0.5)*dy;
        save(upwindOrder + "/N"+num2str(I)+".mat","relUNormInf","relUNorm2","relVNormInf","relVNorm2","tSave","w","J","I","p","tRun")
    end
end

function [D,W] = compactD2(n,h,halfCell)
% Compact second derivative with a physical wall closure.
A = spalloc(n,n,3*n);
C = spalloc(n,n,3*n+4);
F = sparse(n,2);
for i = 2:n-1
    A(i,i-1:i+1) = [1 10 1];
    C(i,i-1:i+1) = [12 -24 12];
end
if halfCell
    % Reis et al., Table 4, fourth-order scheme A.
    c = [-11/3 -1/3 1 -1/21];
    alpha = 1;
    F(1,1) = 64/21;
    F(n,2) = 64/21;
else
    c = [145/12 -76/3 29/2 -4/3 1/12];
    alpha = 10;
end
A(1,1:2) = [1 alpha];
A(n,n-1:n) = [alpha 1];
C(1,1:numel(c)) = c;
C(n,n-numel(c)+1:n) = fliplr(c);
if halfCell
    E = A\([C F]/h^2);
    D = sparse(E(:,1:n));
    W = E(:,n+1:n+2);
else
    E = A\(C/h^2);
    D = sparse(E(2:n-1,2:n-1));
    W = E(2:n-1,[1 n]);
end
end
function D = compactHalfDerivative(m,h)
% Reis et al., Table 2, fourth-order scheme A.
A = spalloc(m,m,3*m);
C = spalloc(m,m+1,2*m+6);
for i = 2:m-1
    A(i,i-1:i+1) = [1 22 1];
    C(i,i:i+1) = [-24 24];
end
c = [-9/8 19/3 -21/4 0 1/24];
A(1,1:2) = [1 -5];
A(m,m-1:m) = [-5 1];
C(1,1:5) = c;
C(m,m-3:m+1) = -fliplr(c);
D = sparse(A\(C/h));
end
function D = compactD1(n,h)
A = spalloc(n,n,3*n);
C = spalloc(n,n,4*n);
for i=2:n-1             % it would otherwise exceed the matrix dimension
    A(i,i-1:i+1) = [1 4 1];
    C(i,i-1:i+1) = [-3 0 3];
end
A(1,1:2) = [1 3];
C(1,1:4) = [-17/6, 3/2, 3/2, -1/6];
A(n,n-1:n) = [3 1];
%C(n,n-3:n) = [-1/6, 3/2, 3/2, -17/6];   % the sign is wrong- the right-boundary 1st-derivative stencil requires a sign reversal
C(n,n-3:n) = [1/6, -3/2, -3/2, 17/6];
D = 1/h*sparse(A\C);
end
function [qx,qy] = upwind_derivatives(Q,j,i,a,b,dx,dy,uType,upwindOrder,U_lid)
[nr,nc] = size(Q);
if strcmp(upwindOrder,'UP1')
    if a>=0
        if i==1
            qx = 2*Q(j,i)/dx;
        else
            qx = (Q(j,i)-Q(j,i-1))/dx;
        end
    else
        if i==nc
            qx = -2*Q(j,i)/dx;
        else
            qx = (Q(j,i+1)-Q(j,i))/dx;
        end
    end
    if b >=0
        if j == 1
            qy = 2*Q(j,i)/dy;
        else
            qy = (Q(j,i)-Q(j-1,i))/dy;
        end
    else
        if j== nr
            qy = 2*(U_lid-Q(j,i))/dy;
        else
            qy = (Q(j+1,i)-Q(j,i))/dy;
        end
    end
elseif strcmp(upwindOrder,'UP2')
    if a>=0
        if i>=3
            qx = (3*Q(j,i)-4*Q(j,i-1)+Q(j,i-2))/(2*dx);
        elseif i==2 && strcmp(uType,'v')
            qx = (5*Q(j,i)-9*Q(j,i-1))/(3*dx);
        elseif i==1
            qx = (3*Q(j,i) + Q(j,i+1))/(3*dx);
        else
            qx = (Q(j,i+1)-Q(j,i-1))/(2*dx);
        end
    else
        if i<=nc-2
            qx = (-3*Q(j,i) + 4*Q(j,i+1) - Q(j,i+2))/(2*dx);
        elseif i == nc-1 && strcmp(uType,'v')
            qx = (-5*Q(j,i) + 9*Q(j,i+1))/(3*dx);
        elseif i==nc
            qx = (-3*Q(j,i)-Q(j,i-1))/(3*dx);
        else
            qx = (Q(j,i+1)-Q(j,i-1))/(2*dx);
        end
    end
    if b >=0
        if j >=3
            qy = (3*Q(j,i) - 4*Q(j-1,i)+Q(j-2,i))/(2*dy);
        elseif j==2 && strcmp(uType,'u')
            qy = (5*Q(j,i)-9*Q(j-1,i))/(3*dy);
        elseif j==1
            qy = (3*Q(j,i) + Q(j+1,i))/(3*dy);
        else
            qy = (Q(j+1,i)-Q(j-1,i))/(2*dy);
        end
    else
        if j <= nr-2
            qy = (-3*Q(j,i)+4*Q(j+1,i)-Q(j+2,i))/(2*dy);
        elseif j == nr-1 && strcmp(uType,'u')
            qy = (-5*Q(j,i)+9*Q(j+1,i)-4*U_lid)/(3*dy);
        elseif j==nr
            qy = (4*U_lid-3*Q(j,i)-Q(j-1,i))/(3*dy);
        else
            qy = (Q(j+1,i)-Q(j-1,i))/(2*dy);
        end
    end
else
    fprintf("error, invalid scheme\n")
end
end

function [Dp,Dm] = biasedD1(n,h,halfCell)

% Fourth-order biased first derivative with shifted wall stencils.
if halfCell
    x = [0, 0.5:1:n-0.5, n];
else
    x = 0:n-1;
end
m = length(x);
Dp = spalloc(m-2,m,5*(m-2));

for i = 2:m-1
    iStart = max(1,min(i-3,m-4));
    ind = iStart:iStart+4;
    r = x(ind)-x(i);
    A = [ones(1,5);r;r.^2;r.^3;r.^4];
    c = A\[0;1;0;0;0];
    Dp(i-1,ind) = c'/h;
end
Dm = -Dp(end:-1:1,end:-1:1);
end

function Qhalf = interp4(Q)
n = size(Q,1);
Qhalf = zeros(n-1,size(Q,2));
Qhalf(2:n-2,:) = (-Q(1:n-3,:)+ 9*Q(2:n-2,:)+ 9*Q(3:n-1,:) -Q(4:n,:))/16;
Qhalf(1,:) = (5*Q(1,:) + 15*Q(2,:)- 5*Q(3,:) + Q(4,:))/16;
Qhalf(end,:) = (Q(n-3,:) - 5*Q(n-2,:)+ 15*Q(n-1,:) + 5*Q(n,:))/16;
end