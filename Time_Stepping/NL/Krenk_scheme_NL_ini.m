function [Para, Fvalue, Time_ini] = ...
            Krenk_scheme_NL_ini(Para,dt,n) % parameters / time step size
%% Krenk scheme (initialization) for nonlinear analysis
% S.B. Kwon (09/16/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

tic;
Para.alphaf = 0.5; % f = f*(1-alphaf) + alphaf*fnew
Para.p = 1; % one-stages
Para.g = 1; % gamma = 1;

% Parameters
%Para.alpha
Para.kappa = 1 + Para.alpha;
Para.a1 = Para.kappa/2;
Para.a2 = 1/dt;
Para.a3 = 2/Para.kappa/dt^2;
Para.a4 = -1;
Para.a5 = Para.a3*dt;
Para.a6 = -2/Para.kappa;
Para.a7 = Para.alphaf;
Para.a8 = 1-Para.alphaf;

Para.a9 = 1 + Para.a6;
Para.a10 = -2*Para.a5;
Para.a11 = Para.a3*2;
Time_ini = toc;

% intialize Fvalue (considering all intermediate stages)
Fvalue = sparse(n,1);
