function [Mat, Para, Fvalue, Time_ini] = ...
            NohBathe_scheme_ini(Para,dt, ... % parameters / time step size
            M,C,K, ... % Matrix
            solve_opt)
%% Noh-Bathe UTS (initialization)
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

tic;
Para.alphaf = 1; % f = fnew
Para.p = 2; % two-stages
Para.g = [Para.gamma 1]; % gamma = [gamma 1];

% Parameters
%Para.gamma
Para.q1 = (1-2*Para.gamma)/(2*Para.gamma*(1-Para.gamma));
Para.q2 = 0.5 - Para.gamma*Para.q1;
Para.q0 = -Para.q1-Para.q2+0.5;
Para.a0 = Para.gamma*dt;
Para.a1 = 0.5*(Para.gamma*dt)^2;
Para.a2 = Para.a0/2;
Para.a3 = (1-Para.gamma)*dt;
Para.a4 = 0.5*((1-Para.gamma)*dt)^2;
Para.a5 = Para.q0*Para.a3;
Para.a6 = (0.5+Para.q1)*Para.a3;
Para.a7 = Para.q2*Para.a3;

Mat.M = M;
Mat.diag_M = 0;
if isdiag(Mat.M)
    Mat.diag_M = 1; Mat.invM = 1./diag(Mat.M);
    Mat.LM = []; Mat.UM = []; Mat.M = [];
else
    if solve_opt==0 % LU
        [Mat.LM,Mat.UM]=lu(Mat.M);
        Mat.invM = []; Mat.M = [];
    elseif solve_opt==0.5 % LUP
        [Mat.LM,Mat.UM,Mat.PM]=lu(Mat.M);
        Mat.invM = []; Mat.M = [];
    elseif solve_opt==3 % inverse
        Mat.invM = inv(Mat.M);
        Mat.LM = []; Mat.UM = []; Mat.M = [];
    else
        Mat.LM = []; Mat.UM = []; Mat.invM = [];
    end
end
Time_ini = toc;

% intialize Fvalue (considering all intermediate stages)
Fvalue = sparse(2*size(M,1),1);