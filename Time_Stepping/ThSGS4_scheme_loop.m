function [d_new,v_new,a_new,f,Time_loop,dtemp,vtemp,atemp] = ...
            ThSGS4_scheme_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            Fvalue,...%Force value
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT)
%% Three-stage GSSSS scheme for time-stepping loop
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(d,1);

R = f;
tic;
f(Set_load) = Load((step-1+Para.g(1))*dt);
R = Fvalue(1:n,:) + Para.a14*R + Para.a13*f + M*(Para.a6*a) - C*(v + Para.a7*a) - K*(d + Para.a8*a + Para.a9*v);
if Mat.diag_Me == 1 % Me is diagonal matrix
    a_03 = Mat.invMe.*R;
else
    if solve_opt==0
        a_03=Mat.UMe\(Mat.LMe\R);
    elseif solve_opt==0.5
        a_03=Mat.UMe\(Mat.LMe\(Mat.PMe*R));
    elseif solve_opt==1
        a_03 = Mat.Me\R;
    elseif solve_opt==2
        a_03 = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [a_03(:,Rind),~]=pcg(Mat.Me,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a_03 = Mat.invMe*R;
    end 
end
v_03= v + Para.a10*a + Para.a4*a_03;
d_03 = d + Para.a11*a + Para.a12*v + Para.a5*a_03; 
Time_loop = toc; 

R = f;
tic;
f(Set_load) = Load((step-1+Para.g(2))*dt);
R = Fvalue(n+1:2*n,:) + Para.a14*R + Para.a13*f + M*(Para.a6*a_03) - C*(v_03 + Para.a7*a_03) - K*(d_03 + Para.a8*a_03 + Para.a9*v_03);
if Mat.diag_Me == 1 % Me is diagonal matrix
    a_06 = Mat.invMe.*R;
else
    if solve_opt==0
        a_06=Mat.UMe\(Mat.LMe\R);
    elseif solve_opt==0.5
        a_06=Mat.UMe\(Mat.LMe\(Mat.PMe*R));
    elseif solve_opt==1
        a_06 = Mat.Me\R;
    elseif solve_opt==2
        a_06 = zeros(n,size(R,2));
        for Rind = 1:size(R,2)
            [a_06(:,Rind),~]=pcg(Mat.Me,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a_06 = Mat.invMe*R;
    end 
end
v_06 = v_03 + Para.a10*a_03 + Para.a4*a_06;
d_06 = d_03 + Para.a11*a_03 + Para.a12*v_03 + Para.a5*a_06; 
Time_loop = Time_loop + toc; 

R = f;
tic;
f(Set_load) = Load((step)*dt);
R = Fvalue(2*n+1:3*n,:) + Para.a14*R + Para.a13*f + M*(Para.a6*a_06) - C*(v_06 + Para.a7*a_06) - K*(d_06 + Para.a8*a_06 + Para.a9*v_06);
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
v_new = v_06 + Para.a10*a_06 + Para.a4*a_new;
d_new = d_06 + Para.a11*a_06 + Para.a12*v_06 + Para.a5*a_new; 
Time_loop = Time_loop + toc; 

dtemp = [d_03; d_06]; vtemp = [v_03; v_06]; atemp = [a_03; a_06];