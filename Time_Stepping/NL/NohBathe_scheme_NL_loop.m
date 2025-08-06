function [d_new,v_new,a_new,fext,Time_loop,Niter,d05,v05,a05] = ...
            NohBathe_scheme_NL_loop(Para,dt, ... % Bathe parameters / time step size
            Mat, ... % Matrix
            M,damping_opt,doffree,ncoord,ndof,nodes,Nel,Nnodes,elems,materials, ... % Matrix
            nodloads, ...% Force function
            Fvalue,...%Force value
            bcs, ... % Boundary conditions
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT)
%% Noh-Bathe scheme for time-stepping loop
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix

n = size(M,1);
dofspec = (1:n)'; dofspec(doffree) = [];
n = size(d,1);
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
d05(doffree) = d(doffree) + Para.a0*v(doffree) + Para.a1*a(doffree);
[~,Cfunc,Kfunc,fext] = globalTL_dyn(ncoord,ndof,nodes,nodes+reshape(d05,ndof,Nnodes)',Nel,Nnodes,elems,materials,nodloads,t);
R = Fvalue(doffree,:) + fext(doffree) - Kfunc(doffree,:)*d05 - Cfunc(doffree,:)*(v + Para.a0*a);
if Mat.diag_M == 1 % M is diagonal matrix
    a05(doffree) = Mat.invM.*R;
else
    if solve_opt==0
        a05(doffree)=Mat.UM\(Mat.LM\R);
    elseif solve_opt==0.5
        a05(doffree)=Mat.UM\(Mat.LM\(Mat.PM*R));
    elseif solve_opt==1
        a05(doffree) = Mat.M\R;
    elseif solve_opt==2
        for Rind = 1:size(R,2)
            [a05(doffree,Rind),~]=pcg(Mat.M,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a05(doffree) = Mat.invM*R;
    end 
end 
v05(doffree) = v(doffree) + Para.a2*(a(doffree) + a05(doffree));
Time_loop = Time_loop + toc; 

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
d_new(doffree) = d05(doffree) + Para.a3*v05(doffree) + Para.a4*a05(doffree);
[~,Cfunc,Kfunc,fext] = globalTL_dyn(ncoord,ndof,nodes,nodes+reshape(d_new,ndof,Nnodes)',Nel,Nnodes,elems,materials,nodloads,t);
R = Fvalue(n+doffree,:) + fext(doffree) - Kfunc(doffree,:)*d_new - Cfunc(doffree,:)*(v05 + Para.a3*a05);
if Mat.diag_M == 1 % M is diagonal matrix
    a_new(doffree) = Mat.invM.*R;
else
    if solve_opt==0
        a_new(doffree)=Mat.UM\(Mat.LM\R);
    elseif solve_opt==0.5
        a_new(doffree)=Mat.UM\(Mat.LM\(Mat.PM*R));
    elseif solve_opt==1
        a_new(doffree) = Mat.M\R;
    elseif solve_opt==2
        for Rind = 1:size(R,2)
            [a_new(doffree,Rind),~]=pcg(Mat.M,R(:,Rind),TOL,MAXIT);
        end
    elseif solve_opt==3
        a_new(doffree) = Mat.invM*R;
    end 
end
v_new(doffree) = v05(doffree) + Para.a5*a(doffree) + Para.a6*a05(doffree) + Para.a7*a_new(doffree);
Time_loop = Time_loop + toc; 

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