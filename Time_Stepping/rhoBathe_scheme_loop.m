function [d_new,v_new,a_new,f,Time_loop,d05,v05,a05] = ...
            rhoBathe_scheme_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            Fvalue,...%Force value
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT)
%% rhoBathe scheme for time-stepping loop
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(d,1);

f(Set_load) = Load((step-1+Para.gamma)*dt);    
tic
R = Fvalue(1:n,:) + f + M*(Para.a9*a+Para.a4*v+Para.a0*d) + C*(Para.a10*a+Para.a11*v+Para.a1*d);
if Mat.diag_Ke1 == 1 % Ke1 is diagonal matrix
    d05 = Mat.invKe1.*R;
else
    if solve_opt==0
        d05=Mat.UKe1\(Mat.LKe1\R);
    elseif solve_opt==0.5
        d05=Mat.UKe1\(Mat.LKe1\(Mat.PKe1*R));
    elseif solve_opt==1
        d05 = Mat.Ke1\R;
    elseif solve_opt==2
        d05 = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [d05(:,Rind),~]=pcg(Mat.Ke1,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        d05 = Mat.invKe1*R;
    end 
end 
a05 = Para.a0*(d05-d)-Para.a4*v-Para.a9*a;
v05 = v + Para.a12*a + Para.a13*a05;
Time_loop = toc; 

f(Set_load) = Load((step)*dt);   
tic;
R = Fvalue(n+1:2*n,:) + f + M*(Para.a2*d+Para.a5*v+Para.a6*v05+Para.a7*a+Para.a8*a05) + C*(Para.a3*d+Para.a7*v+Para.a8*v05);
if Mat.diag_Ke2 == 1 % Ke2 is diagonal matrix
    d_new = Mat.invKe2.*R;
else
    if solve_opt==0
        d_new=Mat.UKe2\(Mat.LKe2\R);
    elseif solve_opt==0.5
        d_new=Mat.UKe2\(Mat.LKe2\(Mat.PKe2*R));
    elseif solve_opt==1
        d_new = Mat.Ke2\R;
    elseif solve_opt==2
        d_new = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [d_new(:,Rind),~]=pcg(Mat.Ke2,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        d_new = Mat.invKe2*R;
    end 
end
v_new = Para.a3*(d_new - d) - Para.a7*v - Para.a8*v05;
a_new = Para.a3*(v_new - v) - Para.a7*a - Para.a8*a05;
Time_loop = Time_loop + toc; 