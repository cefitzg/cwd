%--------------------------------------------------------------------------
% File that creates the model werner example
% It stores it in a mat-file named cervid.mat.
% The model is taken from:
%--------------------------------------------------------------------------
% CERVID
%--------------------------------------------------------------------------
clear all;

syms x1 x2 x3 x4 ...
    a b g m mu ep tau

x    = [x1; x2; x3; x4]; 

% outputs:
%h    = x;  
h = [x4];

% no input:
u    = [];

% parameters:
p     = [a; b; g; m; mu; ep; tau];

% dynamic equations:    
f = [a-x1*(b*x2+g*x3+m); ...
    x1*(b*x2+g*x3)-x2*(m+mu); ...
    ep*x2-tau*x3;...
    mu*x2]; 
%     
% initial conditions:    
ics  = [];

% which initial conditions are known:
known_ics = [0,0,0,1];

save('cwd_model','x','h','u','p','f','ics','known_ics');