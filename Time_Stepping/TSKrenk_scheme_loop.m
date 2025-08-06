function [d_new,v_new,a_new,f,Time_loop,dtemp,vtemp,atemp] = ...
            TSKrenk_scheme_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            Fvalue,...%Force value
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT)
%% Two-stage Krenk scheme for time-stepping loop
% S.B. Kwon (09/16/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(d,1);

R = f;
tic;
f(Set_load) = Load((step-1+Para.g(1))*dt);
R = Fvalue(1:n,:) + Para.a8*R + Para.a7*f + Para.a4*(K*d) + Para.a5*(M*v);
if Mat.diag_Ke == 1 % Me is diagonal matrix
    dd = Mat.invKe.*R;
else
    if solve_opt==0
        dd=Mat.UKe\(Mat.LKe\R);
    elseif solve_opt==0.5
        dd=Mat.UKe\(Mat.LKe\(Mat.PKe*R));
    elseif solve_opt==1
        dd = Mat.Ke\R;
    elseif solve_opt==2
        dd = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [dd(:,Rind),~]=pcg(Mat.Ke,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        dd = Mat.invKe*R;
    end 
end
d_05 = d + dd;
v_05 = Para.a9*v + Para.a5*dd;
a_05 = Para.a4*a + Para.a10*v + Para.a11*dd;
Time_loop = toc; 

R = f;
tic;
f(Set_load) = Load((step)*dt);
R = Fvalue(n+1:2*n,:) + Para.a8*R + Para.a7*f + Para.a4*(K*d_05) + Para.a5*(M*v_05);
if Mat.diag_Ke == 1 % Me is diagonal matrix
    dd = Mat.invKe.*R;
else
    if solve_opt==0
        dd=Mat.UKe\(Mat.LKe\R);
    elseif solve_opt==0.5
        dd=Mat.UKe\(Mat.LKe\(Mat.PKe*R));
    elseif solve_opt==1
        dd = Mat.Ke\R;
    elseif solve_opt==2
        dd = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [dd(:,Rind),~]=pcg(Mat.Ke,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        dd = Mat.invKe*R;
    end 
end
d_new = d_05 + dd;
v_new = Para.a9*v_05 + Para.a5*dd;
a_new = Para.a4*a_05 + Para.a10*v_05 + Para.a11*dd;
Time_loop = Time_loop + toc; 

dtemp = [d_05]; vtemp = [v_05]; atemp = [a_05];