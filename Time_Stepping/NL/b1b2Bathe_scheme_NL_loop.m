function [d_new,v_new,a_new,fext,Time_loop,Niter,d05,v05,a05] = ...
            b1b2Bathe_scheme_NL_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,doffree,ncoord,ndof,nodes,Nel,Nnodes,elems,materials, ... % Matrix
            nodloads, ...% Force function
            Fvalue,...%Force value
            bcs, ... % Boundary conditions
            d,v,a,f,step, ... % current state
            solve_opt, show_opt, MAXIT_NL, TOL_rel_NL, TOL_abs_NL, TOL, MAXIT)
%% b1b2Bathe scheme for time-stepping loop for nonlinear dynamics
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(M,1);
dofspec = (1:n)'; dofspec(doffree) = [];
a05 = a; v05 = v; d05 = d;
a_new = a; v_new = v; d_new = d;
Time_loop = 0;
Niter = 0;

t = (step-1+Para.gamma)*dt;
for ibc = 1:size(bcs.bcs,1)
    nodenum = bcs.bcs(ibc,1);
    for ind = 1:ndof
        if bcs.bcs(ibc,ind+1) == 1
            d05(ndof*(nodenum-1)+ind) = bcs.disfunc{ibc,ind}(t);
            v05(ndof*(nodenum-1)+ind) = bcs.velfunc{ibc,ind}(t);
        end
    end
end
tic
a05(dofspec) = -a(dofspec) + 2*(v05(dofspec) - v(dofspec))/(Para.gamma*dt);
a05(doffree) = a(doffree); v05(doffree) = v(doffree) + Para.gamma*dt*a(doffree); d05(doffree) = d(doffree) + Para.gamma*dt*v(doffree) + (Para.gamma*dt)^2/2*a(doffree);
[Nfunc,Cfunc,Kfunc,fext] = globalTL_dyn(ncoord,ndof,nodes,nodes+reshape(d05,ndof,Nnodes)',Nel,Nnodes,elems,materials,nodloads,t);
r = M(doffree,:)*a05 + Nfunc(doffree) - fext(doffree) - Fvalue(doffree,:);
Time_loop = Time_loop + toc; 
%%% Newton-Raphson method
for iter = 1:MAXIT_NL
    if show_opt; fprintf('  1-stage: %d iter - ',iter); end
    R = -r;
    tic;
    Ke = Kfunc(doffree,doffree) + Para.a0*M(doffree,doffree) + Para.a1*Cfunc(doffree,doffree);
    if solve_opt == 0 || solve_opt==0.5 || solve_opt==1 || solve_opt==3
        d_d = Ke\R;
    elseif solve_opt==2
        d_d = zeros(length(doffree),size(R,2));
        for Rind = 1:size(R,2)
            [d_d(:,Rind),~]=pcg(Ke,R(:,Rind),TOL,MAXIT);
        end
    end 
    d_a = Para.a0*d_d;
    d_v = Para.a13*d_a;
    a05(doffree) = a05(doffree) + d_a;
    v05(doffree) = v05(doffree) + d_v;
    d05(doffree) = d05(doffree) + d_d;
    [Nfunc,Cfunc,Kfunc,fext] = globalTL_dyn(ncoord,ndof,nodes,nodes+reshape(d05,ndof,Nnodes)',Nel,Nnodes,elems,materials,nodloads,t);
    r = M(doffree,:)*a05 + Nfunc(doffree) - fext(doffree) - Fvalue(doffree,:);
    Time_loop = toc; 
    Normres = norm(r,Inf);
    if show_opt; fprintf('  Inf-Norm of residual: %e \n',Normres); end
    if norm(fext(doffree),Inf)>1e-14; if Normres/norm(fext(doffree),Inf) < TOL_rel_NL; break; end
    else; if Normres < TOL_abs_NL; break; end; end   
end 
Niter = Niter + iter;

t = (step)*dt;
for ibc = 1:size(bcs.bcs,1)
    nodenum = bcs.bcs(ibc,1);
    for ind = 1:ndof
        if bcs.bcs(ibc,ind+1) == 1
            d_new(ndof*(nodenum-1)+ind) = bcs.disfunc{ibc,ind}(t);
            v_new(ndof*(nodenum-1)+ind) = bcs.velfunc{ibc,ind}(t);
        end
    end
end
tic
a_new(dofspec) = -a(dofspec) + 2*(v_new(dofspec) - v(dofspec))/(dt);
a_new(doffree) = a(doffree); v_new(doffree) = v(doffree) + Para.gamma*dt*a(doffree); d_new(doffree) = d(doffree) + Para.gamma*dt*v(doffree) + (Para.gamma*dt)^2/2*a(doffree);
[Nfunc,Cfunc,Kfunc,fext] = globalTL_dyn(ncoord,ndof,nodes,nodes+reshape(d_new,ndof,Nnodes)',Nel,Nnodes,elems,materials,nodloads,t);
r = M(doffree,:)*a_new + Nfunc(doffree) - fext(doffree) - Fvalue(n+doffree,:);
Time_loop = Time_loop + toc; 
%%% Newton-Raphson method
for iter = 1:MAXIT_NL
    if show_opt; fprintf('  2-stage: %d iter - ',iter); end
    R = -r;
    tic;
    Ke = Kfunc(doffree,doffree) + Para.a2*M(doffree,doffree) + Para.a3*Cfunc(doffree,doffree);
    if solve_opt == 0 || solve_opt==0.5 || solve_opt==1 || solve_opt==3
        d_d = Ke\R;
    elseif solve_opt==2
        d_d = zeros(length(doffree),size(R,2));
        for Rind = 1:size(R,2)
            [d_d(:,Rind),~]=pcg(Ke,R(:,Rind),TOL,MAXIT);
        end
    end 
    d_v = Para.a3*d_d;
    d_a = Para.a3*v_d;
    a_new(doffree) = a_new(doffree) + d_a;
    v_new(doffree) = v_new(doffree) + d_v;
    d_new(doffree) = d_new(doffree) + d_d;
    [Nfunc,Cfunc,Kfunc,fext] = globalTL_dyn(ncoord,ndof,nodes,nodes+reshape(d_new,ndof,Nnodes)',Nel,Nnodes,elems,materials,nodloads,t);
    r = M(doffree,:)*a_new + Nfunc(doffree) - fext(doffree) - Fvalue(n+doffree,:);
    Time_loop = toc; 
    Normres = norm(r,Inf);
    if show_opt; fprintf('  Inf-Norm of residual: %e \n',Normres); end
    if norm(fext(doffree),Inf)>1e-14; if Normres/norm(fext(doffree),Inf) < TOL_rel_NL; break; end
    else; if Normres < TOL_abs_NL; break; end; end   
end 
Niter = Niter + iter;

end


function [Nfunc,Cfunc,Kfunc,fext] = globalTL_dyn(ncoord,ndof,nodes,nodes_c,Nel,Nnodes,elems,materials,nodloads,t)
    if ncoord == 1
        error('did not anything for 1D case for total Lagrangian')
    elseif ncoord == 2
        if ndof == 2
            [Nfunc,Cfunc,Kfunc,fext] = TwoDglobalTL_dyn(nodes,nodes_c,Nel,Nnodes,elems,materials,nodloads,t);
        elseif ndof == 3
            [Nfunc,Cfunc,Kfunc,fext] = TwoD3DOFglobalTL_dyn(nodes,nodes_c,Nel,Nnodes,elems,materials,nodloads,t);
        else
            error('');
        end
    elseif ncoord == 3
        if ndof == 3
            [Nfunc,Cfunc,Kfunc,fext] = ThreeDglobalTL_dyn(nodes,nodes_c,Nel,Nnodes,elems,materials,nodloads,t);
        else
            error('');
        end
    end
end