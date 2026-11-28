% chronic wasting disease ode model
%figures 1 and 3 in "The effect of predation on the dynamics of
%Chronic Wasting Disease in deer"
%updated so eps is eps1, as it is safer in MATLAB.
function  desolver
clear all; clc; close all;
global game gami K eps1  mue mui  rhosW rhoiW  r rhofac gam xiW xifac tend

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



% using new notation and new model with SI term
formatSpecF = '%6.2f\n';
% specify parameters
d = 0.1;
b = 0.6;
r=b-d;

mui = 0.6;

mue=0.2;
game = 1;  %wlog
gami = 0.1;

eps1 = 0.1 ;
rhofac = 0.5;
xifac=0;

K = 30;
gam = eps1*game+gami*mue;
% the list of rho_iW values
plist = [0,0.1,0.15, 0.5 ];

figure(10)
plot(K*ones(length(plist),1),plist,'*')
hold on

for j = 1:length(plist)
    letters = 'abcd';
    rhoiW = plist(j);
    rhosW = rhoiW*rhofac;
    xiW = xifac*rhoiW;


    %specify the output points
    t_start = -1500;
    tstep = 0.1;
    t_end = 100;
    tend=t_end;
    tspan = [t_start:tstep:t_end];

    s0 = [K;0.01;0];  %  format s0 = [U;V;...] as a column vector
    % integrate the ode's
    [T,S] = ode23s(@deRHS,tspan, s0, odeset('maxstep',1));
    X = S(:,1);
    Y = S(:,2);
    E = S(:,3);
    % plot the time course of the solution
    figure(j)
    plot(T,X/K,T,Y/K  , 'linewidth',1.5)
    legend('boxoff')
    legend('S/K','I/K','fontsize',11)
    xlabel('t (years)','fontsize',14)
    ylabel('Density/K','fontsize',14) %10-30 updated to have y axis as per journal request.
    axis([0 tend 0 1])
    title( strcat('\rho_iW = ',sprintf(formatSpecF,rhoiW)),'fontsize',14)
    set(gcf,'Units','centimeters','Position',[2 2 8.75 10.75])

    % print(gcf,fullfile('eps_files', ...
    %     sprintf('figure3_%c.eps',letters(j))),'-depsc','-painters','-loose')


    hold on

    % % plot the I-S phase portrait of the solution
    % figure(4+j)
    % plot( X/K, Y/K , 'linewidth',2)
    % %legend('S/K','I/K','E','fontsize',20)
    % xlabel('S/K','fontsize',20)
    % ylabel('I/K')
    % title( strcat('\rho_iW = ',sprintf(formatSpecF,rhoiW)),'fontsize',18)

end

%the bifurcation diagram

% the endemic curve

rhoiW = 0:0.01:0.99;
rhosW =  rhoiW*rhofac;
xiW = xifac*rhoiW;

Kt = r*mue*( mui  +  rhoiW)./( eps1.*(1+xiW)*game.*(r - rhosW) + gami*mue*r -  gami*mue*rhosW);

figure(10)
plot( Kt, rhoiW , Kt,  r*ones(length(K),1)/rhofac)
hold on


xlabel('K','FontSize',14)
ylabel('\rho_iW','FontSize',14)
text(60,0.1,'III','fontsize',18)
text(60,0.5,'II','fontsize',18)

text(10, 0.9 ,'I','fontsize',18)

text(10,1.2,'IV','fontsize',18)

%the Hopf bifurcation curve

[kp,rhoiW] = meshgrid(0:.25:150,0:.01:1);

Hc=Hpf(kp,rhoiW);

figure(10)
contour(kp,rhoiW,Hc,[0,0] ,'linewidth',1.5)

axis([0 100 0 1])

hold off

set(gcf,'Units','centimeters','Position',[2 2 18 18])
% print(gcf,fullfile('eps_files','figure1.eps'), ...
%     '-depsc','-painters','-loose')

end

%the right hand side for ode simulation:
function s_prime=deRHS(t,s)
global game gami K eps1  mue mui  rhosW rhoiW  r xiW
S = s(1);
II = s(2);
E = s(3);

fS= r*S*(1- (S+II)/K)-game*S*E -gami*S*II -rhosW*S;

fII=game*S*E+ gami*S*II -mui*II-rhoiW*II;

fE=eps1*(1+xiW)*II-mue*E;

s_prime = [fS,fII, fE]'  ;
end

% the Hopf bifurcation curve
function out = Hpf(K,rhoiW)
global  game gami  eps1  mue mui r rhofac xifac
rhosW=rhoiW*rhofac;
xiW = xifac*rhoiW;
gam = eps1*(1+xiW)*game+gami*mue;
M = rhoiW+mui;
beta = (M.*(3*mue+r - rhosW) + M.^2 +  mue^2);
% this formula assumes xiW=0;
c3=eps1*game.*gam.^2.*(r-rhosW).*(gam-M*gami);
c2=-gam.*r.*(gami*mue.*(2*M.^2*gami*mue-3*gam.*M.^2-3*gam.*M*mue)+beta.*gam.^2);
c1=-mue*r^2.*(gami*mue*(M.^2*gami*mue-3*gam.*M.^2-2*gam.*M*mue)+beta.*gam.^2);
c0=-M.*r^3*mue^3.*(gam-M*gami);
out = K.^3.*c3 +K.^2.*c2+K.*c1+c0;

end


