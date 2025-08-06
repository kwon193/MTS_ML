function [d_new,v_new,a_new,f,Time_loop,dtemp,vtemp,atemp] = ...
            TSGS4_scheme_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            Fvalue,...%Force value
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT)
%% Two-stage GSSSS scheme for time-stepping loop
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(d,1);

R = f;
tic;
f(Set_load) = Load((step-1+Para.g(1))*dt);
R = Fvalue(1:n,:) + Para.a14*R + Para.a13*f + M*(Para.a6*a) - C*(v + Para.a7*a) - K*(d + Para.a8*a + Para.a9*v);
if Mat.diag_Me == 1 % Me is diagonal matrix
    a_05 = Mat.invMe.*R;
else
    if solve_opt==0
        a_05=Mat.UMe\(Mat.LMe\R);
    elseif solve_opt==0.5
        a_05=Mat.UMe\(Mat.LMe\(Mat.PMe*R));
    elseif solve_opt==1
        a_05 = Mat.Me\R;
    elseif solve_opt==2
        a_05 = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [a_05(:,Rind),~]=pcg(Mat.Me,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a_05 = Mat.invMe*R;
    end 
end
v_05= v + Para.a10*a + Para.a4*a_05;
d_05 = d + Para.a11*a + Para.a12*v + Para.a5*a_05; 
Time_loop = toc; 

R = f;
tic;
f(Set_load) = Load((step)*dt);
R = Fvalue(n+1:2*n,:) + Para.a14*R + Para.a13*f + M*(Para.a6*a_05) - C*(v_05 + Para.a7*a_05) - K*(d_05 + Para.a8*a_05 + Para.a9*v_05);
if Mat.diag_Me == 1 % Me is diagonal matrix
    a_new = Mat.invMe.*R;
else
    if solve_opt==0
        a_new=Mat.UMe\(Mat.LMe\R);
    elseif solve_opt==0.5
        a_new=Mat.UMe\(Mat.LMe\(Mat.PMe*R));
    elseif solve_opt==1
        a_new = Mat.Me\R;
    elseif solve_opt==2
        a_new = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [a_new(:,Rind),~]=pcg(Mat.Me,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a_new = Mat.invMe*R;
    end 
end
v_new = v_05 + Para.a10*a_05 + Para.a4*a_new;
d_new = d_05 + Para.a11*a_05 + Para.a12*v_05 + Para.a5*a_new; 
Time_loop = Time_loop + toc; 

dtemp = d_05; vtemp = v_05; atemp = a_05;