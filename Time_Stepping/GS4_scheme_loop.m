function [d_new,v_new,a_new,f,Time_loop,dtemp,vtemp,atemp] = ...
            GS4_scheme_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            Fvalue,...%Force value
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT)
%% GSSSS scheme for time-stepping loop
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(d,1);

R = f;
tic;
f(Set_load) = Load((step)*dt);
R = Fvalue + Para.a14*R + Para.a13*f + M*(Para.a6*a) - C*(v + Para.a7*a) - K*(d + Para.a8*a + Para.a9*v);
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
v_new = v + Para.a10*a + Para.a4*a_new;
d_new = d + Para.a11*a + Para.a12*v + Para.a5*a_new; 
Time_loop = toc; 

dtemp = []; vtemp = []; atemp = [];