function [Mat, Para, Fvalue, Time_ini] = ...
            TSKrenk_scheme_ini(Para,dt, ... % parameters / time step size
            M,C,K, ... % Matrix
            solve_opt)
%% Two-stage Krenk scheme (initialization)
% S.B. Kwon (09/16/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

tic;
Para.alphaf = 0.5; % f = f*(1-alphaf) + alphaf*fnew
Para.p = 2; % two-stages
Para.g = [0.5 1]; % gamma = [0.5 1];
dt = dt/2;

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

Mat.Ke = Para.a1*K + Para.a2*C + Para.a3*M;
Mat.diag_Ke = 0;
if isdiag(Mat.Ke)
    Mat.diag_Ke = 1; Mat.invKe = 1./diag(Mat.Ke);
    Mat.LKe = []; Mat.UKe = []; Mat.Ke = [];
else
    if solve_opt==0 % LU
        [Mat.LKe,Mat.UKe]=lu(Mat.Ke);
        Mat.invKe = []; Mat.Ke = [];
    elseif solve_opt==0.5 % LUP
        [Mat.LKe,Mat.UKe,Mat.PKe]=lu(Mat.Ke);
        Mat.invKe = []; Mat.Ke = [];
    elseif solve_opt==3 % inverse
        Mat.invKe = inv(Mat.Ke);
        Mat.LKe = []; Mat.UKe = []; Mat.Ke = [];
    else
        Mat.LKe = []; Mat.UKe = []; Mat.invKe = [];
    end
end
Time_ini = toc;

% intialize Fvalue (considering all intermediate stages)
Fvalue = sparse(Para.p*size(M,1),1);