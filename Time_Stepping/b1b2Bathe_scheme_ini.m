function [Mat, Para, Fvalue, Time_ini] = ...
            b1b2Bathe_scheme_ini(Para,dt, ... % parameters / time step size
            M,C,K, ... % Matrix
            solve_opt)
%% b1b2Bathe UTS (initialization)
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

tic;
Para.alphaf = 1; % f = fnew
Para.p = 2; % two-stages
Para.g = [Para.gamma 1]; % gamma = [gamma 1];

% Parameters
%Para.beta1, Para.beta2, Para.gamma
Para.delta = 0.5; Para.alpha = 1/4;
Para.q1 = Para.gamma*(Para.beta1+Para.beta2-1)+1-Para.beta2;
Para.q2 = (1-Para.gamma)*Para.beta2; 
Para.q0 = Para.gamma*(1-Para.beta1);
Para.a0 = 1/Para.alpha/Para.gamma^2/dt^2;
Para.a1 = Para.delta/Para.alpha/Para.gamma/dt;
Para.a2 = 1/dt^2/Para.q2^2;
Para.a3 = 1/dt/Para.q2;
Para.a4 = 1/Para.alpha/Para.gamma/dt;
Para.a5 = (Para.q0+Para.q2)/dt/Para.q2^2;
Para.a6 = Para.q1/dt/Para.q2^2; 
Para.a7 = Para.q0/Para.q2;
Para.a8 = Para.q1/Para.q2;
Para.a9 = 1/(2*Para.alpha)-1;
Para.a10 = (Para.delta-2*Para.alpha)*Para.gamma*dt/2/Para.alpha;
Para.a11 = Para.delta/Para.alpha-1;
Para.a12 = Para.gamma*dt*(1-Para.delta); 
Para.a13 = Para.delta*Para.gamma*dt;

Mat.Ke1 = K + Para.a0*M + Para.a1*C;
Mat.Ke2 = K + Para.a2*M + Para.a3*C;
Mat.diag_Ke1 = 0; Mat.diag_Ke2 = 0;
if isdiag(Mat.Ke1)
    Mat.diag_Ke1 = 1; Mat.invKe1 = 1./diag(Mat.Ke1);
    Mat.LKe1 = []; Mat.UKe1 = []; Mat.Ke1 = [];
else
    if solve_opt==0 % LU
        [Mat.LKe1,Mat.UKe1]=lu(Mat.Ke1);
        Mat.invKe1 = []; Mat.Ke1 = [];
    elseif solve_opt==0.5 % LUP
        [Mat.LKe1,Mat.UKe1,Mat.PKe1]=lu(Mat.Me);
        Mat.invKe1 = []; Mat.Ke1 = [];
    elseif solve_opt==3 % inverse
        Mat.invKe1 = inv(Mat.Ke1);
        Mat.LKe1 = []; Mat.UKe1 = []; Mat.Ke1 = [];
    else
        Mat.LKe1 = []; Mat.UKe1 = []; Mat.invKe1 = [];
    end
end
if isdiag(Mat.Ke2)
    Mat.diag_Ke2 = 1; Mat.invKe2 = 1./diag(Mat.Ke2);
    Mat.LKe2 = []; Mat.UKe2 = []; Mat.Ke2 = [];
else
    if solve_opt==0 % LU
        [Mat.LKe2,Mat.UKe2]=lu(Mat.Ke2);
        Mat.invKe2 = []; Mat.Ke2 = [];
    elseif solve_opt==0.5 % LUP
        [Mat.LKe2,Mat.UKe2,Mat.PKe2]=lu(Mat.Me);
        Mat.invKe2 = []; Mat.Ke2 = [];
    elseif solve_opt==3 % inverse
        Mat.invKe2 = inv(Mat.Ke2);
        Mat.LKe2 = []; Mat.UKe2 = []; Mat.Ke2 = [];
    else
        Mat.LKe2 = []; Mat.UKe2 = []; Mat.invKe2 = [];
    end
end
Time_ini = toc;

% intialize Fvalue (considering all intermediate stages)
Fvalue = sparse(2*size(M,1),1);