function [Mat, Para, Fvalue, Time_ini] = ...
            GS4_interp_scheme_ini(Para,dt, ... % parameters / time step size
            M,C,K, ... % Matrix
            solve_opt)
%% GSSSS scheme with linear interpolation (initialization)
% S.B. Kwon (09/11/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

tic;
Para.alphaf = Para.W1; % f = f*(1-alphaf) + alphaf*fnew
Para.p = 2; % one-stages with linear interpolation
% Para.g = 1; % gamma = 1;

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

Mat.Me = Para.a1*M + Para.a2*C + Para.a3*K;
Mat.diag_Me = 0;
if isdiag(Mat.Me)
    Mat.diag_Me = 1; Mat.invMe = 1./diag(Mat.Me);
    Mat.LMe = []; Mat.UMe = []; Mat.Me = [];
else
    if solve_opt==0 % LU
        [Mat.LMe,Mat.UMe]=lu(Mat.Me);
        Mat.invMe = []; Mat.Me = [];
    elseif solve_opt==0.5 % LUP
        [Mat.LMe,Mat.UMe,Mat.PMe]=lu(Mat.Me);
        Mat.invMe = []; Mat.Me = [];
    elseif solve_opt==3 % inverse
        Mat.invMe = inv(Mat.Me);
        Mat.LMe = []; Mat.UMe = []; Mat.Me = [];
    else
        Mat.LMe = []; Mat.UMe = []; Mat.invMe = [];
    end
end

Mat.K = K;
Mat.diag_K = 0;
if isdiag(Mat.K)
    Mat.diag_K = 1; Mat.invK = 1./diag(Mat.K);
    Mat.LK = []; Mat.UK = [];
else
    if solve_opt==0 % LU
        [Mat.LK,Mat.UK]=lu(Mat.K);
        Mat.invK = []; Mat.K = [];
    elseif solve_opt==0.5 % LUP
        [Mat.LK,Mat.UK,Mat.PK]=lu(Mat.K);
        Mat.invK = []; Mat.K = [];
    elseif solve_opt==3 % inverse
        Mat.invK = inv(Mat.K);
        Mat.LK = []; Mat.UK = []; Mat.K = [];
    else
        Mat.LK = []; Mat.UK = []; Mat.invK = [];
    end
end
Time_ini = toc;

% intialize Fvalue (considering all intermediate stages)
Fvalue = sparse(2*size(M,1),1);