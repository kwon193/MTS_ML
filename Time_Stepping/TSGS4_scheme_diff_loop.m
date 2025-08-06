function [d_new,v_new,a_new,f,Time_loop,dtemp,vtemp,atemp] = ...
            TSGS4_scheme_diff_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            Fvalue,...%Force value
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT)
%% Two-stage GSSSS scheme different parameters for time-stepping loop
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(d,1);

R = f;
tic;
f(Set_load) = Load((step-1+Para.g(1))*dt);
R = Fvalue(1:n,:) + Para.a14(1)*R + Para.a13(1)*f + M*(Para.a6(1)*a) - C*(v + Para.a7(1)*a) - K*(d + Para.a8(1)*a + Para.a9(1)*v);
if Mat.diag_Me(1) == 1 % Me is diagonal matrix
    a_05 = Mat.invMe_1.*R;
else
    if solve_opt==0
        a_05=Mat.UMe_1\(Mat.LMe_1\R);
    elseif solve_opt==0.5
        a_05=Mat.UMe_1\(Mat.LM_1e\(Mat.PMe_1*R));
    elseif solve_opt==1
        a_05 = Mat.Me_1\R;
    elseif solve_opt==2
        a_05 = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [a_05(:,Rind),~]=pcg(Mat.Me_1,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a_05 = Mat.invMe_1*R;
    end 
end
v_05= v + Para.a10(1)*a + Para.a4(1)*a_05;
d_05 = d + Para.a11(1)*a + Para.a12(1)*v + Para.a5(1)*a_05; 
Time_loop = toc; 

R = f;
tic;
f(Set_load) = Load((step)*dt);
R = Fvalue(n+1:2*n,:) + Para.a14(2)*R + Para.a13(2)*f + M*(Para.a6(2)*a_05) - C*(v_05 + Para.a7(2)*a_05) - K*(d_05 + Para.a8(2)*a_05 + Para.a9(2)*v_05);
if Mat.diag_Me(2) == 1 % Me is diagonal matrix
    a_new = Mat.invMe_2.*R;
else
    if solve_opt==0
        a_new=Mat.UMe_2\(Mat.LMe_2\R);
    elseif solve_opt==0.5
        a_new=Mat.UMe_2\(Mat.LMe_2\(Mat.PMe*R));
    elseif solve_opt==1
        a_new = Mat.Me_2\R;
    elseif solve_opt==2
        a_new = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [a_new(:,Rind),~]=pcg(Mat.Me_2,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a_new = Mat.invMe_2*R;
    end 
end
v_new = v_05 + Para.a10(2)*a_05 + Para.a4(2)*a_new;
d_new = d_05 + Para.a11(2)*a_05 + Para.a12(2)*v_05 + Para.a5(2)*a_new; 
Time_loop = Time_loop + toc; 

dtemp = d_05; vtemp = v_05; atemp = a_05;