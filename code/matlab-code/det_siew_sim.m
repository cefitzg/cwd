clear
clc
close all

%deterministic simulation of the S-I-E-W for varied omega. 

%Use Keener's plotting options
formatSpecF = '%6.2f\n';
set(0,                           ...
    'defaultaxesfontsize', 12,   ...
    'defaultaxeslinewidth', 1.25, ...
    'defaultlinelinewidth', 1.5, ...
    'defaultpatchlinewidth', 1.7);
set(groot,'defaultAxesXColor','k');
set(groot,'defaultAxesYColor','k');
set(groot,'defaultAxesZColor','k');
set(groot,'defaultTextColor','k');
set(groot,'defaultLegendTextColor','k');


%6-6 changed eps to eps1. No numerical issue, but eps1 is a better
%practice in MATLAB. eps is not protected but rather unsafe to use in MATLAB. I also adjusted parameters in particular, rw=0.3.

%updated 10-30 to plot all at once.

%dimensional system

% specify parameters
d = 0.1;
b = 0.6;
r=b-d;
mui = 0.6;
mue=0.2;
game = 1;  %wlog
gami = 0.1;
eps1 = 0.1;
K = 30;
rho = 0.01; %this is rho_s. I modify rho_i = omega*rho_s
alpha=0.05;
rw=0.3;
Kw=3.0;

omega=1; %bifurcation parameter

%specify the output points
t_start = -15000;
tstep = 0.1;
t_end = 1000;
tend=t_end;
tspan = [t_start:tstep:t_end]';

f=@(t,P)[r*P(1).*(1- (P(1)+P(2))/K) - game*P(1).*P(3) - gami*P(1).*P(2) - rho*P(1).*P(4); ...
    game*P(1).*P(3) + gami*P(1).*P(2) - mui*P(2) - omega*rho*P(2).*P(4); ...
    eps1*P(2) - mue*P(3); ...
    alpha*(rho*P(1).*P(4) + omega*rho*P(2).*P(4))+rw*P(4).*(1-P(4)/Kw)];


s0 = [K;0.01;0;3];  %  format s0 = [U;V;...] as a column vector
% integrate the ode's
[T,S] = ode23s(f,tspan, s0);
X = S(:,1);
Y = S(:,2);
E = S(:,3);
W = S(:,4);


% plot the time course of the solution
figure(1)
plot(T,X/K, 'linewidth',1.5)
hold on
plot(T,Y/K, 'linewidth',1.5)
plot(T,E, 'linewidth',1.5)
%plot(T,W/K2, 'linewidth',2,'Color','#702963')
%legend('boxoff')
legend('S/K','I/K','E', ...
    'FontSize',11, ...
    'Interpreter','none','Location','northeast')
xlabel('t (years)','fontsize',14)
ylabel('Density/K (S,I), Density (E)','fontsize',13)
axis([0 200 0 1.5])
title( strcat('\omega = ',sprintf(formatSpecF,omega)),'fontsize',14)
% Set figure size
set(gcf,'Units','centimeters', ...
    'Position',[2 2 8 6]);
%uncomment to save plot 
%print(gcf,fullfile('eps_files','figure11a.eps'),'-depsc','-painters')


% plot the time course of the solution
figure(2)
%plot(T,X/K, 'linewidth',2)
%hold on
%plot(T,Y/K, 'linewidth',2)
%plot(T,E, 'linewidth',2)
plot(T,W/Kw, 'linewidth',1.5,'Color','#702963')
%legend('boxoff')
legend('W/K_w', ...
    'FontSize',11,'Interpreter','tex','Location','northeast')
xlabel('t (years)','fontsize',14)
ylabel('Density/K','fontsize',14)
axis([0 200 1 1.05])
title( strcat('\omega = ',sprintf(formatSpecF,omega)),'fontsize',14)
% Set figure size
set(gcf,'Units','centimeters', ...
    'Position',[2 2 8 6]);
%uncomment to save plot 
%print(gcf,fullfile('eps_files','figure11b.eps'),'-depsc','-painters')


omega=4;
f=@(t,P)[r*P(1).*(1- (P(1)+P(2))/K) - game*P(1).*P(3) - gami*P(1).*P(2) - rho*P(1).*P(4); ...
    game*P(1).*P(3) + gami*P(1).*P(2) - mui*P(2) - omega*rho*P(2).*P(4); ...
    eps1*P(2) - mue*P(3); ...
    alpha*(rho*P(1).*P(4) + omega*rho*P(2).*P(4))+rw*P(4).*(1-P(4)/Kw)];
[T2,S2] = ode23s(f,tspan, s0);
X = S2(:,1);
Y = S2(:,2);
E = S2(:,3);
W = S2(:,4);

% plot the time course of the solution
figure(3)
plot(T2,X/K, 'linewidth',1.5)
hold on
plot(T2,Y/K, 'linewidth',1.5)
plot(T2,E, 'linewidth',1.5)
%plot(T,W/K2, 'linewidth',2,'Color','#702963')
%legend('boxoff')
legend('S/K','I/K','E', ...
    'FontSize',11, ...
    'Interpreter','none','Location','northeast')
xlabel('t (years)','fontsize',14)
ylabel('Density/K (S,I), Density (E)','fontsize',13)
axis([0 200 0 1.5])
title( strcat('\omega = ',sprintf(formatSpecF,omega)),'fontsize',14)
% Set figure size
set(gcf,'Units','centimeters', ...
    'Position',[2 2 8 6]);
%uncomment to save plot 
%print(gcf,fullfile('eps_files','figure11c.eps'),'-depsc','-painters')


% plot the time course of the solution
figure(4)
%plot(T,X/K, 'linewidth',2)
%hold on
%plot(T,Y/K, 'linewidth',2)
%plot(T,E, 'linewidth',2)
plot(T2,W/Kw, 'linewidth',1.5,'Color','#702963')
%legend('boxoff')
legend('W/K_w', ...
    'FontSize',11,'Interpreter','tex','Location','northeast')
xlabel('t (years)','fontsize',14)
ylabel('Density/K','fontsize',14)
axis([0 200 1 1.05])
title( strcat('\omega = ',sprintf(formatSpecF,omega)),'fontsize',14)
% Set figure size
set(gcf,'Units','centimeters', ...
    'Position',[2 2 8 6]);
%uncomment to save plot 
%print(gcf,fullfile('eps_files','figure11d.eps'),'-depsc','-painters')

omega=30;
f=@(t,P)[r*P(1).*(1- (P(1)+P(2))/K) - game*P(1).*P(3) - gami*P(1).*P(2) - rho*P(1).*P(4); ...
    game*P(1).*P(3) + gami*P(1).*P(2) - mui*P(2) - omega*rho*P(2).*P(4); ...
    eps1*P(2) - mue*P(3); ...
    alpha*(rho*P(1).*P(4) + omega*rho*P(2).*P(4))+rw*P(4).*(1-P(4)/Kw)];
[T3,S3] = ode23s(f,tspan, s0);
X = S3(:,1);
Y = S3(:,2);
E = S3(:,3);
W = S3(:,4);

% plot the time course of the solution
figure(5)
plot(T3,X/K, 'linewidth',1.5)
hold on
plot(T3,Y/K, 'linewidth',1.5)
plot(T3,E, 'linewidth',1.5)
%plot(T,W/K2, 'linewidth',2,'Color','#702963')
%legend('boxoff')
legend('S/K','I/K','E', ...
    'FontSize',11, ...
    'Interpreter','none','Location','northeast')
xlabel('t (years)','fontsize',14)
ylabel('Density/K (S,I), Density (E)','fontsize',13)
axis([0 200 0 1.5])
title( strcat('\omega = ',sprintf(formatSpecF,omega)),'fontsize',14)
% Set figure size
set(gcf,'Units','centimeters', ...
    'Position',[2 2 8 6]);
%uncomment to save plot 
%print(gcf,fullfile('eps_files','figure11e.eps'),'-depsc','-painters')

% plot the time course of the solution
figure(6)
%plot(T,X/K, 'linewidth',2)
%hold on
%plot(T,Y/K, 'linewidth',2)
%plot(T,E, 'linewidth',2)
plot(T3,W/Kw, 'linewidth',1.5,'Color','#702963')
%legend('boxoff')
legend('W/K_w', ...
    'FontSize',11,'Interpreter','tex','Location','northeast')
xlabel('t (years)','fontsize',14)
ylabel('Density/K','fontsize',14)
axis([0 200 1 1.05])
title( strcat('\omega = ',sprintf(formatSpecF,omega)),'fontsize',14)
% Set figure size
set(gcf,'Units','centimeters', ...
    'Position',[2 2 8 6]);
%uncomment to save plot 
%print(gcf,fullfile('eps_files','figure11f.eps'),'-depsc','-painters')


