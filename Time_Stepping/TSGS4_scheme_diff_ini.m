function [Mat, Para, Fvalue, Time_ini] = ...
            TSGS4_scheme_diff_ini(Para,dt, ... % parameters / time step size
            M,C,K, ... % Matrix
            solve_opt)
%% Two-stage GSSSS scheme different parameters (initialization)
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

tic;
Para.alphaf = Para.W1; % f = f*(1-alphaf) + alphaf*fnew
Para.p = 2; % two-stages
Para.g = [0.5 1]; % gamma = [0.5 1];
dt = dt/2;

% Parameters
%Para.lambda1, Para.lambda2, Para.lambda3, Para.lambda4, Para.lambda5
%Para.W1, Para.W1L1, Para.W2L2, Para.W3L3, Para.W1L4, Para.W2L5, Para.W1L6
Para.a1 = Para.W1L6;
Para.a2 = Para.W2L5*dt;
Para.a3 = Para.W3L3*dt^2;
Para.a4 = Para.lambda5*dt;
Para.a5 = Para.lambda3*dt^2;
Para.a6 = Para.a1- 1;
Para.a7 = Para.W1L4*dt - Para.a2;
Para.a8 = Para.W2L2*dt^2 - Para.a3;
Para.a9 = Para.W1L1*dt;
Para.a10 = Para.lambda4*dt - Para.a4;
Para.a11 = Para.lambda2*dt^2 - Para.a5;
Para.a12 = Para.lambda1*dt;
Para.a13 = Para.W1;
Para.a14 = 1-Para.W1;

Mat.Me_1 = Para.a1(1)*M + Para.a2(1)*C + Para.a3(1)*K;
Mat.diag_Me(1) = 0;
if isdiag(Mat.Me_1)
    Mat.diag_Me(1) = 1; Mat.invMe_1 = 1./diag(Mat.Me_1);
    Mat.LMe_1 = []; Mat.UMe_1 = []; Mat.Me_1 = [];
else
    if solve_opt==0 % LU
        [Mat.LMe_1,Mat.UMe_1]=lu(Mat.Me_1);
        Mat.invMe_1 = []; Mat.Me_1 = [];
    elseif solve_opt==0.5 % LUP
        [Mat.LMe_1,Mat.UMe_1,Mat.PMe_1]=lu(Mat.Me_1);
        Mat.invMe_1 = []; Mat.Me_1 = [];
    elseif solve_opt==3 % inverse
        Mat.invMe_1= inv(Mat.Me_1);
        Mat.LMe_1 = []; Mat.UMe_1 = []; Mat.Me_1 = [];
    else
        Mat.LMe_1= []; Mat.UMe_1 = []; Mat.invMe_1 = [];
    end
end

Mat.Me_2 = Para.a1(2)*M + Para.a2(2)*C + Para.a3(2)*K;
Mat.diag_Me(2) = 0;
if isdiag(Mat.Me_2)
    Mat.diag_Me(2) = 1; Mat.invMe_2 = 1./diag(Mat.Me_2);
    Mat.LMe_2 = []; Mat.UMe_2 = []; Mat.Me_2 = [];
else
    if solve_opt==0 % LU
        [Mat.LMe_2,Mat.UMe_2]=lu(Mat.Me_2);
        Mat.invMe_2 = []; Mat.Me_2 = [];
    elseif solve_2opt==0.5 % LUP
        [Mat.LMe_2,Mat.UMe_2,Mat.PMe_2]=lu(Mat.Me_2);
        Mat.invMe_2 = []; Mat.Me_2 = [];
    elseif solve_opt==3 % inverse
        Mat.invMe_2 = inv(Mat.Me_2);
        Mat.LMe_2 = []; Mat.UMe_2 = []; Mat.Me_2 = [];
    else
        Mat.LMe_2 = []; Mat.UMe_2 = []; Mat.invMe_2 = [];
    end
end
Time_ini = toc;

% intialize Fvalue (considering all intermediate stages)
Fvalue = sparse(Para.p*size(M,1),1);