close all
clear all
clc

Lx = 1;
Ly = 1;
U_lid = 1;

NArr = [40,80,160];
Nplot = 1000;

xPlot = linspace(0,Lx,Nplot);
yPlot = linspace(0,Ly,Nplot);

UPlot = zeros(length(NArr),Nplot);
VPlot = zeros(length(NArr),Nplot);

h = zeros(length(NArr),1);

for k = 1:length(NArr)

    load("N"+num2str(NArr(k))+".mat","I","J","w");

    U = zeros(J+2,I+1);
    V = zeros(J+1,I+2);

    Nu = J*(I-1);

    dx = Lx/I;
    dy = Ly/J;

    h(k) = dx;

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
    
    UPlot(k,:) = interp1([0,y,Ly],[0,u_mid,U_lid],yPlot,'linear');
    
    VPlot(k,:) = interp1([0,x,Lx],[0,v_mid,0],xPlot,'linear');
end

r = h(1)/h(2);

EU12 = sqrt(trapz(yPlot,(UPlot(1,:)-UPlot(2,:)).^2));
EU23 = sqrt(trapz(yPlot,(UPlot(2,:)-UPlot(3,:)).^2));
pU_L2 = log(EU12/EU23)/log(r);

EV12 = sqrt(trapz(xPlot,(VPlot(1,:)-VPlot(2,:)).^2));
EV23 = sqrt(trapz(xPlot,(VPlot(2,:)-VPlot(3,:)).^2));
pV_L2 = log(EV12/EV23)/log(r);

EU12_inf = norm(UPlot(1,:)-UPlot(2,:),Inf);
EU23_inf = norm(UPlot(2,:)-UPlot(3,:),Inf);
EV12_inf = norm(VPlot(1,:)-VPlot(2,:),Inf);
EV23_inf = norm(VPlot(2,:)-VPlot(3,:),Inf);
pU_Linf = log(EU12_inf/EU23_inf)/log(r);
pV_Linf = log(EV12_inf/EV23_inf)/log(r);
fprintf("U L2 order:%.4f\n",pU_L2);
fprintf("V L2 order: %.4f\n",pV_L2);
fprintf("U Linf order:%.4f\n",pU_Linf);
fprintf("V Linf order:%.4f\n",pV_Linf);

U_ext = UPlot(3,:) + (UPlot(3,:)-UPlot(2,:))/(r^pU_L2-1);

V_ext = VPlot(3,:) + (VPlot(3,:)-VPlot(2,:))/(r^pV_L2-1);

%%
close all
clearvars -except pU_L2 pV_L2 U_ext V_ext
clc

Lx = 1;
Ly = 1;
U_lid = 1;

NArr = [10, 20, 40,80,160];
Nplot = 1000;

xPlot = linspace(0,Lx,Nplot);
yPlot = linspace(0,Ly,Nplot);

UPlot = zeros(length(NArr),Nplot);
VPlot = zeros(length(NArr),Nplot);

h = zeros(length(NArr),1);

for k = 1:length(NArr)

    load("N"+num2str(NArr(k))+".mat","I","J","w");

    U = zeros(J+2,I+1);
    V = zeros(J+1,I+2);

    Nu = J*(I-1);

    dx = Lx/I;
    dy = Ly/J;

    h(k) = dx;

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
    
    UPlot(k,:) = interp1([0,y,Ly],[0,u_mid,U_lid],yPlot,'linear');
    
    VPlot(k,:) = interp1([0,x,Lx],[0,v_mid,0],xPlot,'linear');
end

[fig1,ax1] = makePlot("$u/U_{lid}$","$y/L_y$",[1 1],[])
for k=1:length(NArr)
    plot(ax1,UPlot(k,:),yPlot,'linewidth',1.5)
end
plot(ax1,U_ext,yPlot,'k--','linewidth',2)

[fig2,ax2] = makePlot("$x/L_x$","$v/V_{lid}$",[1 1],[])
for k=1:length(NArr)
    plot(ax2,xPlot,VPlot(k,:),'linewidth',1.5)
end
plot(ax2,xPlot,V_ext,'k--','linewidth',2)

% r = h(2)/h(3);
% pU = log((UPlot(1,:)-UPlot(2,:))./(UPlot(2,:)-UPlot(3,:)))/log(r);

for i=1:length(NArr)
    uNorm2(i) = norm(UPlot(i,:) - U_ext,2);
    vNorm2(i) = norm(VPlot(i,:) - V_ext,2);
    uNormInf(i) = norm(UPlot(i,:) - U_ext,Inf);
    vNormInf(i) = norm(VPlot(i,:) - V_ext,Inf);
end

[fig3,ax3] = makePlot("$N$","$L$",[1 1],[]);
xscale('log')
yscale('log')
plot(NArr,uNorm2,'b-o','linewidth',2)
plot(NArr,vNorm2,'r-o','linewidth',2)

plot(NArr,uNormInf,'b--s','linewidth',2)
plot(NArr,vNormInf,'r--s','linewidth',2)

y0 = 1e0
x0 = 1e1;
p = -1;
A = y0/x0^p;
lims = [1e1 5e2];
xlim(ax3,lims)
plot(ax3,lims,A*lims.^p,'k:','linewidth',1.5)
p = -2;
A = y0/x0^p;
plot(ax3,lims,A*lims.^p,'k-.','linewidth',1.5)
legend(ax3,"$||u-U_{exp}||_2$","$||v-V_{exp}||_2$","$||u-U_{exp}||_\infty$","$||v-V_{exp}||_\infty$","$\mathcal{O}(\Delta x)$","$\mathcal{O}(\Delta x^2)$",'interpreter','latex','fontsize',12)

%% DNS data from Maarchi
close all
clear all
clc
data = readmatrix("DNS_Marchi.csv");
U_exp = data(1:15,3);
V_exp = data(16:end,3);

xPlot = 0.0625:0.0625:0.9375; xPlot=xPlot';
yPlot = xPlot;

U_lid = 1;
Lx = 1;
Ly = 1;

NArr = [10, 20, 40,80,160];

UPlot = zeros(length(NArr),length(xPlot));
VPlot = zeros(length(NArr),length(xPlot));

h = zeros(length(NArr),1);

for k = 1:length(NArr)

    load("N"+num2str(NArr(k))+".mat","I","J","w");

    U = zeros(J+2,I+1);
    V = zeros(J+1,I+2);

    Nu = J*(I-1);

    dx = Lx/I;
    dy = Ly/J;

    h(k) = dx;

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
    
    UPlot(k,:) = interp1([0,y,Ly],[0,u_mid,U_lid],yPlot,'linear');
    
    VPlot(k,:) = interp1([0,x,Lx],[0,v_mid,0],xPlot,'linear');
end

[fig1,ax1] = makePlot("$u/U_{lid}$","$y/L_y$",[1 1],[])
for k=1:length(NArr)
    plot(ax1,UPlot(k,:),yPlot,'linewidth',1.5)
end
plot(ax1,U_exp,yPlot,'k--','linewidth',2)

[fig2,ax2] = makePlot("$x/L_x$","$v/V_{lid}$",[1 1],[])
for k=1:length(NArr)
    plot(ax2,xPlot,VPlot(k,:),'linewidth',1.5)
end
plot(ax2,xPlot,V_exp,'k--','linewidth',2)

for i=1:length(NArr)
    uNorm2(i) = norm(UPlot(i,:) - U_exp',2);
    vNorm2(i) = norm(VPlot(i,:) - V_exp',2);
    uNormInf(i) = norm(UPlot(i,:) - U_exp',Inf);
    vNormInf(i) = norm(VPlot(i,:) - V_exp',Inf);
end

[fig3,ax3] = makePlot("$N$","$L$",[1 1],[]);
xscale('log')
yscale('log')
plot(NArr,uNorm2,'b-o','linewidth',2)
plot(NArr,vNorm2,'r-o','linewidth',2)

plot(NArr,uNormInf,'b--s','linewidth',2)
plot(NArr,vNormInf,'r--s','linewidth',2)

y0 = 1e-1
x0 = 1e1;
p = -1;
A = y0/x0^p;
lims = [1e1 5e2];
xlim(ax3,lims)
plot(ax3,lims,A*lims.^p,'k:','linewidth',1.5)
p = -2;
A = y0/x0^p;
plot(ax3,lims,A*lims.^p,'k-.','linewidth',1.5)
legend(ax3,"$||u-U_{exp}||_2$","$||v-V_{exp}||_2$","$||u-U_{exp}||_\infty$","$||v-V_{exp}||_\infty$","$\mathcal{O}(\Delta x)$","$\mathcal{O}(\Delta x^2)$",'interpreter','latex','fontsize',12,'location','southwest')
