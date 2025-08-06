function [d_new,v_new,a_new,f,Time_loop,d05,v05,a05] = ...
            NohBathe_scheme_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            Fvalue,...%Force value
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT)
%% Noh-Bathe scheme for time-stepping loop
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(d,1);

f(Set_load) = Load((step-1+Para.gamma)*dt);    
tic
d05 = d + Para.a0*v + Para.a1*a;
R = Fvalue(1:n,:) + f - K*d05 - C*(v + Para.a0*a);
if Mat.diag_M == 1 % M is diagonal matrix
    a05 = Mat.invM.*R;
else
    if solve_opt==0
        a05=Mat.UM\(Mat.LM\R);
    elseif solve_opt==0.5
        a05=Mat.UM\(Mat.LM\(Mat.PM*R));
    elseif solve_opt==1
        a05 = Mat.M\R;
    elseif solve_opt==2
        a05 = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [d05(:,Rind),~]=pcg(Mat.M,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a05 = Mat.invM*R;
    end 
end 
v05 = v + Para.a2*(a + a05);
Time_loop = toc; 

f(Set_load) = Load((step)*dt);   
tic;
d_new = d05 + Para.a3*v05 + Para.a4*a05;
R = Fvalue(n+1:2*n,:) + f - K*d_new - C*(v05 + Para.a3*a05);
if Mat.diag_M == 1 % M is diagonal matrix
    a_new = Mat.invM.*R;
else
    if solve_opt==0
        a_new=Mat.UM\(Mat.LM\R);
    elseif solve_opt==0.5
        a_new=Mat.UM\(Mat.LM\(Mat.PM*R));
    elseif solve_opt==1
        a_new = Mat.M\R;
    elseif solve_opt==2
        a_new = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [a_new(:,Rind),~]=pcg(Mat.M,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a_new = Mat.invM*R;
    end 
end
v_new = v05 + Para.a5*a + Para.a6*a05 + Para.a7*a_new;
Time_loop = Time_loop + toc; 