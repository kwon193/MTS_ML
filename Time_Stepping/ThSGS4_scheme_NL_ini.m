function [Para, Fvalue, Time_ini] = ...
            ThSGS4_scheme_NL_ini(Para,dt,n) % parameters / time step size
%% Three-stage GSSSS scheme (initialization) for nonlinear analysis
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

tic;
Para.alphaf = Para.W1; % f = f*(1-alphaf) + alphaf*fnew
Para.p = 3; % two-stages
Para.g = [1/3 2/3 1]; % gamma = [0.5 1];
dt = dt/3;

% Parameters
%Para.lambda1, Para.lambda2, Para.lambda3, Para.lambda4, Para.lambda5
%Para.W1, Para.W1L1, Para.W2L2, Para.W3L3, Para.W1L4, Para.W2L5, Para.W1L6
Para.a1 = Para.W1L6;
Para.a2 = Para.W2L5*dt;
Para.a3 = Para.W3L3*dt^2;
Para.a4 = Para.lambda5*dt;
Para.a5 = Para.lambda3*dt^2;
Para.a6 = Para.a1 - 1;
Para.a7 = Para.W1L4*dt - Para.a2;
Para.a8 = Para.W2L2*dt^2 - Para.a3;
Para.a9 = Para.W1L1*dt;
Para.a10 = Para.lambda4*dt - Para.a4;
Para.a11 = Para.lambda2*dt^2 - Para.a5;
Para.a12 = Para.lambda1*dt;
Para.a13 = Para.W1;
Para.a14 = 1-Para.W1;
Time_ini = toc;

% intialize Fvalue (considering all intermediate stages)
Fvalue = sparse(Para.p*n,1);