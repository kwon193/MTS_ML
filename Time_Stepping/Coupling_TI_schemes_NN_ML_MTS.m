function [time_dta,time_dtb,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,ElapsedTime] = ...
            Coupling_TI_schemes_NN_ML_MTS(TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
            mAB,dta,T, ... % time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
            NNnet, ... % Neural Network for Lagrange mutilpliers
            fext,Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt, save_freq) % save data

%%%%%%%% Coupling any TI schemes for two subdomains
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 41; save_freq = 1; end

if ~isfield(ParaA,'show_sub_stage_opt'); ParaA.show_sub_stage_opt = 0; end % 1: show / 0: off
if ~isfield(ParaB,'show_sub_stage_opt'); ParaB.show_sub_stage_opt = 0; end

% Size of matrix
na = size(Ma,1); nb = size(Mb,1); nI = size(ca,1);
lla = bandwidth(Ma); llb = bandwidth(Mb);
if ParaA.p*lla > nI*I.pI
    step4a_opt = 1; % Y*lambda
else
    step4a_opt = 2; % solve eom
end
if ParaB.p*llb > nI*I.pI
    step4b_opt = 1; % Y*lambda
else
    step4b_opt = 2; % solve eom
end

caT = ca'; cbT = cb';

[~,Idof_A] = find(ca); [~,Idof_B] = find(cb);
Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';
MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode;
MInode = (MIanode.*MIbnode)./(MIanode+MIbnode);

caI = full(diag(ca(1:nI,Idof_A(1:nI))));
cbI = full(diag(cb(1:nI,Idof_B(1:nI))));

% Number of independent interpolations for Lambda
if ~isfield(I,'Ltype'); I.Ltype = 'Polynomial'; end
if iscell(I.Ltype)
    LtypeNum = length(I.Ltype); 
else
    LtypeNum = 1;
end

% Time step	
dtb = dta/mAB;
num_t=round(T/dta);
if ParaA.show_sub_stage_opt == 0
    time_dta = (0:save_freq*dta:dta*num_t)';
else
    time_dta = [0; reshape((((save_freq:save_freq:num_t)'*dta-dta)+ParaA.g*dta)',[],1)];
end
if ParaB.show_sub_stage_opt == 0
    time_dtb = [0; reshape((((save_freq:save_freq:num_t)'*dta-dta)+(1:mAB)*dtb)',[],1)];
else
    time_dtb = [0; reshape((((save_freq:save_freq:num_t)'*dta-dta)+reshape((1:mAB)-1+ParaB.g',1,[])*dtb)',[],1)];
end
if LtypeNum == 1
    time_lambda = [0; reshape((((save_freq:save_freq:num_t)'*dta-dta)+I.g*dta)',[],1)];
else
    if ~isfield(I,'gcellcommon')
        I.gcellcommon = 1;
        endlambda_opt = 1;
    else
        endlambda_opt = 0;
        for icell = 1:LtypeNum
            gcellindex{icell}= find(I.gcell{icell},I.gcellcommon);
        end
    end    
    time_lambda = [0; reshape((((save_freq:save_freq:num_t)'*dta-dta)+I.gcellcommon*dta)',[],1)];
end

% Initial matrix (Save data)
da_history = zeros(length(time_dta),length(Nset_Save_da));
va_history = zeros(length(time_dta),length(Nset_Save_va));
aa_history = zeros(length(time_dta),length(Nset_Save_aa));
db_history = zeros(length(time_dtb),length(Nset_Save_db));
vb_history = zeros(length(time_dtb),length(Nset_Save_vb));
ab_history = zeros(length(time_dtb),length(Nset_Save_ab));
lambda_history = zeros(length(time_lambda),length(Nset_Save_lambda));

cnt = 1;
da_history(cnt,:) = da0(Nset_Save_da);
va_history(cnt,:) = va0(Nset_Save_va);
aa_history(cnt,:) = aa0(Nset_Save_aa);
db_history(cnt,:) = db0(Nset_Save_db);
vb_history(cnt,:) = vb0(Nset_Save_vb);
ab_history(cnt,:) = ab0(Nset_Save_ab);
lambda_history(cnt,:) = lambda0(Nset_Save_lambda);

if LtypeNum ~= 1
    lambda0c = zeros(nI*LtypeNum,1);
    for icell = 1:LtypeNum
        lambda0c((icell-1)*nI+1:icell*nI) = lambda0*I.LiniPortion{icell};
    end
    lambda0 = lambda0c; clear lambda0c;
end

% initial condition
da = da0; va = va0; aa = aa0;
if issparse(Ma); fa = sparse(na,1); else; fa = zeros(na,1); end
fa(Set_load_A) = Load_A(0);
[MatA, ParaA, ~, ElapsedTime.Time_ini_A] = ...
            feval(strcat(TI_typeA,'_ini'),ParaA,dta, ... % parameters / time step size
            Ma,Da,Ka, ...
            solve_opt);

db = db0; vb = vb0; ab = ab0;
if issparse(Mb); fb = sparse(nb,1); else; fb = zeros(nb,1); end
fb(Set_load_B) = Load_B(0);
[MatB, ParaB, ~, ElapsedTime.Time_ini_B] = ...
            feval(strcat(TI_typeB,'_ini'),ParaB,dtb, ... % parameters / time step size
            Mb,Db,Kb, ...
            solve_opt);

lambdam = lambda0;

% For interpolation for Lagrange multipliers
if ~isfield(I,'Ltype'); I.Ltype = 'Polynomial'; end
if iscell(I.Ltype)
    WLambda = cell(LtypeNum,1);
    for icell = 1:LtypeNum
        [WAcell,wAcell] = weights_L(I.Ltype{icell}, I.gcell{icell}, I.pIcell{icell}, 1, ParaA.p, ParaA.g, ParaA.alphaf);
        [WBcell,wBcell] = weights_L(I.Ltype{icell}, I.gcell{icell}, I.pIcell{icell}, mAB, ParaB.p, ParaB.g, ParaB.alphaf);
        [WLcell,wLcell] = weights_L(I.Ltype{icell}, I.gcell{icell}, I.pIcell{icell}, 1, 1, 1, 1);
        WLambda{icell} = [wLcell; WLcell'];
        if icell == 1
            wA = wAcell;
            wB = wBcell;
            WA = WAcell;
            WB = WBcell;            
        else
            wA = [wA, wAcell];
            wB = [wB, wBcell];
            WA = [WA, WAcell];
            WB = [WB, WBcell];
        end
    end
else
    [WA,wA] = weights_L(I.Ltype, I.g, I.pI, 1, ParaA.p, ParaA.g, ParaA.alphaf);
    [WB,wB] = weights_L(I.Ltype, I.g, I.pI, mAB, ParaB.p, ParaB.g, ParaB.alphaf);
    [WL,wL] = weights_L(I.Ltype, I.g, I.pI, 1, 1, 1, 1);
    WLambda = [wL; WL'];
end

% For interpolation for Continuity conditions
[WhatA,whatA] = weights_B(I.Btype, I.ghat, I.pI, 1, ParaA.p, ParaA.g, dta);
[WhatB,whatB,CC_interp_type] = weights_B(I.Btype, I.ghat, I.pI, mAB, ParaB.p, ParaB.g, dtb);

I.B0A = I.B.*whatA; I.B0B = I.B.*whatB;
if CC_interp_type == 0 || CC_interp_type == 3 % Simple Linear || Simple Average
    I.BmA = I.B.*WhatA;
    I.BmB = I.B.*WhatB;
elseif CC_interp_type == 1 || CC_interp_type == 4 || CC_interp_type == 5 % Polynomial || Mean Value || Piecewise_Linear
    I.BlA = I.B.*WhatA;
    for knd = 1:mAB
        I.BlB(:,:,knd) = I.B.*WhatB(:,knd);
    end
elseif CC_interp_type == 2 || CC_interp_type == 6 % Polynomial_include_stage || Piecewise_Linear_include_stage
    for knd = 1:ParaA.p
        I.BlA(:,:,knd) = I.B.*WhatA(:,knd);
    end
    for knd = 1:mAB*ParaB.p
        I.BlB(:,:,knd) = I.B.*WhatB(:,knd);
    end
end

tic;
nwAcaT = -kron(wA,caT);
WAcaT = kron(WA,caT);
Str(mAB).nwBcbT = [];
Str(mAB).WBcbT = [];
for j = 1:mAB
    Str(j).nwBcbT = -kron(wB(:,j:mAB:end),cbT);
    Str(j).WBcbT = kron(WB(:,:,j),cbT);
end
ElapsedTime.kron_ini = toc;


lambda0A = lambda0;
lambda0B = lambda0;
lambda0Aold = lambda0;
lambda0Bold = lambda0;

% va0 = va(NNnet.doffreeA); da0 = da(NNnet.doffreeA);
% vb0 = vb(NNnet.doffreeB); db0 = db(NNnet.doffreeB);
% finta0 = NNnet.Da*va0 + NNnet.Ka*da0;
% fintb0 = NNnet.Db*vb0 + NNnet.Kb*db0;
% fintIa0A = finta0(NNnet.dofInIA);
% fintIb0A = fintb0(NNnet.dofInIB);
% fintIa0B = finta0(NNnet.dofInIA);
% fintIb0B = fintb0(NNnet.dofInIB);
% fIa0A = fa(Idof_A);
% fIb0A = fb(Idof_B);
% fIa0B = fa(Idof_A);
% fIb0B = fb(Idof_B);

if SAV.option
    tic;
    Etotal = va'*Ma*va + da'*Ka*da + vb'*Mb*vb + db'*Kb*db;
    r = Etotal + SAV.c0; % SAV
    xi = 1;
    if ParaA.show_sub_stage_opt == 1
        LmxiA = ParaA.g;
        L0xiA = 1 - LmxiA;
    end
    if ParaB.show_sub_stage_opt == 0
        LmxiB = (1:mAB)/mAB;
    else
        LmxiB = reshape((1:mAB)-1+ParaB.g',1,[])/mAB;
    end
    L0xiB = 1 - LmxiB;
    upsilon = round((SAV.qmax)/2)+1;
    ElapsedTime.SAV_ini = toc;    
else
    ElapsedTime.SAV_ini = 0;
end

%%% 2nd step: MY = C'
Yda = zeros(na,I.pI*nI);
Yva = zeros(na,I.pI*nI);
Yaa = zeros(na,I.pI*nI);
% For subdomain A
[Yda,Yva,Yaa,~,ElapsedTime.MTS_2step_A,Yda_int,Yva_int,Yaa_int] = ...
            feval(strcat(TI_typeA,'_loop'),ParaA,dta, ... % parameters / time step size
            MatA, ... % Matrix
            Ma,Da,Ka, ... % Matrix
            1,@(t)0, ...% Force function
            WAcaT,...%Force value
            Yda, Yva, Yaa, sparse(na,1),0, ... % current state
            solve_opt, TOL, MAXIT);
if CC_interp_type == 2 || CC_interp_type == 6 || ParaA.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
    Yda_allall = pagetranspose(reshape([Yda_int; Yda]',[I.pI*nI,na,ParaA.p]));
    Yva_allall = pagetranspose(reshape([Yva_int; Yva]',[I.pI*nI,na,ParaA.p]));
    Yaa_allall = pagetranspose(reshape([Yaa_int; Yaa]',[I.pI*nI,na,ParaA.p]));
end
% For subdomain B
Yab = zeros(nb,I.pI*nI);
Yvb = zeros(nb,I.pI*nI);
Ydb = zeros(nb,I.pI*nI);
for j=1:mAB
    [Ydb,Yvb,Yab,~,ElapsedTime.MTS_2step_B,Ydb_int,Yvb_int,Yab_int] = ...
            feval(strcat(TI_typeB,'_loop'),ParaB,dtb, ... % parameters / time step size
            MatB, ... % Matrix
            Mb,Db,Kb, ... % Matrix
            1,@(t)0, ...% Force function
            Str(j).WBcbT,...%Force value
            Ydb,Yvb,Yab,sparse(nb,1),0, ... % current state
            solve_opt, TOL, MAXIT);

    if j==1
        Ydb_all = Ydb;        Yvb_all = Yvb;        Yab_all = Yab;
        if CC_interp_type == 2 || CC_interp_type == 6 || ParaB.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
            Ydb_allall = pagetranspose(reshape([Ydb_int; Ydb]',[I.pI*nI,nb,ParaB.p]));
            Yvb_allall = pagetranspose(reshape([Yvb_int; Yvb]',[I.pI*nI,nb,ParaB.p]));
            Yab_allall = pagetranspose(reshape([Yab_int; Yab]',[I.pI*nI,nb,ParaB.p]));
        end
    else
        Ydb_all(:,:,j) = Ydb;        Yvb_all(:,:,j) = Yvb;        Yab_all(:,:,j) = Yab;
        if CC_interp_type == 2 || CC_interp_type == 6 || ParaB.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
            Ydb_allall(:,:,(j-1)*ParaB.p+(1:ParaB.p)) = pagetranspose(reshape([Ydb_int; Ydb]',[I.pI*nI,nb,ParaB.p]));
            Yvb_allall(:,:,(j-1)*ParaB.p+(1:ParaB.p)) = pagetranspose(reshape([Yvb_int; Yvb]',[I.pI*nI,nb,ParaB.p]));
            Yab_allall(:,:,(j-1)*ParaB.p+(1:ParaB.p)) = pagetranspose(reshape([Yab_int; Yab]',[I.pI*nI,nb,ParaB.p]));
        end
    end
end

% Construct Hmat matrix
tic;
B0A = kron(I.B0A,ca); B0B = kron(I.B0B,cb);
if CC_interp_type == 0 || CC_interp_type == 3 % Simple Linear || Simple Average
    BmA = kron(I.BmA,ca);
    BmB = kron(I.BmB,cb);
    Hmat = BmA*[Yaa; Yva; Yda] + BmB*[Yab; Yvb; Ydb];
elseif CC_interp_type == 1 || CC_interp_type == 4 || CC_interp_type == 5 % Polynomial || Mean Value || Piecewise_Linear
    BlA = kron(I.BlA,ca);
    BlB = zeros(I.pI*nI,3*nb,mAB);
    for ind = 1:mAB
        BlB(:,:,ind) = kron(I.BlB(:,:,ind),cb);
    end
    Hmat = BlA*[Yaa; Yva; Yda] + sum(pagemtimes(BlB, [Yab_all; Yvb_all; Ydb_all]),3);
elseif CC_interp_type == 2 || CC_interp_type == 6 % Polynomial_include_stage || Piecewise_Linear_include_stage
    BlA = zeros(I.pI*nI,3*na,ParaA.p);
    BlB = zeros(I.pI*nI,3*nb,mAB*ParaB.p);
    for ind = 1:ParaA.p
        BlA(:,:,ind) = kron(I.BlA(:,:,ind),ca);
    end
    for ind = 1:mAB*ParaB.p
        BlB(:,:,ind) = kron(I.BlB(:,:,ind),cb);
    end
    Hmat = sum(pagemtimes(BlA, [Yaa_allall; Yva_allall; Yda_allall]),3) ...
         + sum(pagemtimes(BlB, [Yab_allall; Yvb_allall; Ydb_allall]),3);
end
if solve_opt==0 % LU
    [LHmat,UHmat]=lu(Hmat);
elseif solve_opt==0.5 % LUP
    [LHmat,UHmat,PHmat]=lu(Hmat);
elseif solve_opt==3
    invHmat=inv(Hmat);
end
ElapsedTime.MTS_2step_Hmat = toc;

% Time-stepping loop
ElapsedTime.A = 0; ElapsedTime.B = 0;
ElapsedTime.A_NN = 0; ElapsedTime.B_NN = 0;
ElapsedTime.MTS_1step_A = 0; ElapsedTime.MTS_1step_B = 0;
ElapsedTime.MTS_3step = 0;
ElapsedTime.MTS_4step_A = 0; ElapsedTime.MTS_4step_B = 0;
ElapsedTime.SAV = 0;

fa_pre = fa; fb_pre = fb;
for step=1:num_t
    dam1 = da; vam1 = va; aam1 = aa;
    dbm1 = db; vbm1 = vb; abm1 = ab;

    if mod(step,2)
        %%% Predict Lambda
        % For subdomain A
        lambdaA = zeros(ParaA.p*nI,1); fintA = zeros(ParaA.p*na,1);
        fa_pre = fa;
        tic;
        for ind = 1:ParaA.p
            time = (step-1)*dta;
            fa(Set_load_A) = Load_A(time); fb(Set_load_B) = Load_B(time);
            fa0 = fa; fb0 = fb;
            time = (step-1+ParaA.g(ind))*dta;
            fa(Set_load_A) = Load_A(time); fb(Set_load_B) = Load_B(time);
            dt = ParaA.g(ind)*dta;
            lambdaA(nI*(ind-1)+1:nI*ind) = NN_lambda(NNnet,da,va,aa,db,vb,ab,lambda0A,fa,fb,dt,MIanode,MIbnode,MInode,caI,cbI,Idof_A,Idof_B,nI,dam1,vam1,aam1,dbm1,vbm1,abm1,fa0,fb0,Set_load_A,Set_load_B);
            fintA(na*(ind-1)+1:na*ind) = caT*lambdaA(nI*(ind-1)+1:nI*ind);
        end
        ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
        lambda0A = lambdaA(end-nI+1:end);
        % For subdomain B 
        lambdaB = zeros(ParaB.p*nI,mAB); fintB = zeros(ParaB.p*nb,mAB);
        for j=1:mAB
            fb_pre = fb;
            tic;
            for ind = 1:ParaB.p
                time = (step-1)*dta;
                fa(Set_load_A) = Load_A(time); fb(Set_load_B) = Load_B(time);
                fa0 = fa; fb0 = fb;
                time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
                fa(Set_load_A) = Load_A(time); fb(Set_load_B) = Load_B(time);            
                dt = (j-1+ParaB.g(ind))*dtb;
                lambdaB(nI*(ind-1)+1:nI*ind,j) = NN_lambda(NNnet,da,va,aa,db,vb,ab,lambda0B,fa,fb,dt,MIanode,MIbnode,MInode,caI,cbI,Idof_A,Idof_B,nI,dam1,vam1,aam1,dbm1,vbm1,abm1,fa0,fb0,Set_load_A,Set_load_B);
                fintB(nb*(ind-1)+1:nb*ind,j) = cbT*lambdaB(nI*(ind-1)+1:nI*ind,j);
            end
            ElapsedTime.B_NN = ElapsedTime.B_NN + toc;
        end
        lambda0B = lambdaB(end-nI+1:end,end);

        lambdam = lambda0B;
        lambdaj = lambdaA;
    
        %%% 1st step: M z = F
        % For subdomain A
        [da,va,aa,fa,Time_a_loop,da_int,va_int,aa_int] = ...
                feval(strcat(TI_typeA,'_loop'),ParaA,dta, ... % parameters / time step size
                MatA, ... % Matrix
                Ma,Da,Ka, ... % Matrix
                Set_load_A,Load_A, ...% Force function
                -fintA,...%Force value
                da,va,aa,fa_pre,step, ... % current state
                solve_opt, TOL, MAXIT);    
        ElapsedTime.A = ElapsedTime.A + Time_a_loop;
    
        if ParaA.show_sub_stage_opt == 1
            da_all = [da_int; da];
            va_all = [va_int; va];
            aa_all = [aa_int; aa];
        end
    
        % For subdomain B 
        for j=1:mAB
            [db,vb,ab,fb,Time_b_loop,db_int,vb_int,ab_int] = ...
                    feval(strcat(TI_typeB,'_loop'),ParaB,dtb, ... % parameters / time step size
                    MatB, ... % Matrix
                    Mb,Db,Kb, ... % Matrix
                    Set_load_B,Load_B, ...% Force function
                    -fintB(:,j),...%Force value
                    db,vb,ab,fb_pre,(step-1)*mAB+j, ... % current state
                    solve_opt, TOL, MAXIT);
            ElapsedTime.B = ElapsedTime.B + Time_b_loop;
    
            if j==1
                dbj = db;        vbj = vb;        abj = ab;
                if ParaB.show_sub_stage_opt == 1
                    dbj_all = [db_int; db];
                    vbj_all = [vb_int; vb];
                    abj_all = [ab_int; ab];
                end
            else
                dbj(:,j) = db;        vbj(:,j) = vb;        abj(:,j) = ab;
                if ParaB.show_sub_stage_opt == 1
                    dbj_all(:,j) = [db_int; db];
                    vbj_all(:,j) = [vb_int; vb];
                    abj_all(:,j) = [ab_int; ab];
                end
            end
        end
    else


        %%% 1st step: M zbar = F
        % For subdomain A
        [dabar,vabar,aabar,fa,Time_abar_loop,dabar_int,vabar_int,aabar_int] = ...
                feval(strcat(TI_typeA,'_loop'),ParaA,dta, ... % parameters / time step size
                MatA, ... % Matrix
                Ma,Da,Ka, ... % Matrix
                Set_load_A,Load_A, ...% Force function
                nwAcaT*lambdam,...%Force value
                da,va,aa,fa,step, ... % current state
                solve_opt, TOL, MAXIT);
        ElapsedTime.MTS_1step_A = ElapsedTime.MTS_1step_A + Time_abar_loop;
        if CC_interp_type == 2 || CC_interp_type == 6 || ParaA.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
            dabar_allall = reshape([dabar_int; dabar],[na,ParaA.p]);
            vabar_allall = reshape([vabar_int; vabar],[na,ParaA.p]);
            aabar_allall = reshape([aabar_int; aabar],[na,ParaA.p]);
        end
    
        % For subdomain B 
        for j=1:mAB
            if j==1; dbbar = db; vbbar = vb; abbar = ab; end
            [dbbar,vbbar,abbar,fb,Time_bbar_loop,dbbar_int,vbbar_int,abbar_int] = ...
                    feval(strcat(TI_typeB,'_loop'),ParaB,dtb, ... % parameters / time step size
                    MatB, ... % Matrix
                    Mb,Db,Kb, ... % Matrix
                    Set_load_B,Load_B, ...% Force function
                    Str(j).nwBcbT*lambdam,...%Force value
                    dbbar,vbbar,abbar,fb,(step-1)*mAB+j, ... % current state
                    solve_opt, TOL, MAXIT);
            ElapsedTime.MTS_1step_B = ElapsedTime.MTS_1step_B + Time_bbar_loop;
    
            if j==1
                dbbar_all = dbbar;        vbbar_all = vbbar;        abbar_all = abbar;
                if CC_interp_type == 2 || CC_interp_type == 6 || ParaB.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                    dbbar_allall = reshape([dbbar_int; dbbar],[nb,ParaB.p]);
                    vbbar_allall = reshape([vbbar_int; vbbar],[nb,ParaB.p]);
                    abbar_allall = reshape([abbar_int; abbar],[nb,ParaB.p]);
                end
            else
                dbbar_all(:,j) = dbbar;        vbbar_all(:,j) = vbbar;        abbar_all(:,j) = abbar;
                if CC_interp_type == 2 || CC_interp_type == 6 || ParaB.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                    dbbar_allall(:,(j-1)*ParaB.p+(1:ParaB.p)) = reshape([dbbar_int; dbbar],[nb,ParaB.p]);
                    vbbar_allall(:,(j-1)*ParaB.p+(1:ParaB.p)) = reshape([vbbar_int; vbbar],[nb,ParaB.p]);
                    abbar_allall(:,(j-1)*ParaB.p+(1:ParaB.p)) = reshape([abbar_int; abbar],[nb,ParaB.p]);
                end
            end
        end    
    
        tic
        %%% 3rd step: BY labmda = -FI + B zbar         
        % Calculate Lagrange multipliers
        % Construct Hrhs vector
        if CC_interp_type == 0 || CC_interp_type == 3 % Simple Linear || Simple Average
            Hrhs = BmA*[aabar; vabar; dabar] + BmB*[abbar; vbbar; dbbar] ...
                + B0A*[aa; va; da] + B0B*[ab; vb; db];
        elseif CC_interp_type == 1 || CC_interp_type == 4 || CC_interp_type == 5 % Polynomial || Mean Value || Piecewise_Linear
            Hrhs = BlA*[aabar; vabar; dabar] + sum(pagemtimes(BlB, permute([abbar_all; vbbar_all; dbbar_all],[1 3 2])),3) ...
                + B0A*[aa; va; da] + B0B*[ab; vb; db];
        elseif CC_interp_type == 2 || CC_interp_type == 6 % Polynomial_include_stage || Piecewise_Linear_include_stage
            Hrhs = sum(pagemtimes(BlA, permute([aabar_allall; vabar_allall; dabar_allall],[1 3 2])),3) ...
                + sum(pagemtimes(BlB, permute([abbar_allall; vbbar_allall; dbbar_allall],[1 3 2])),3) ...
                + B0A*[aa; va; da] + B0B*[ab; vb; db];
        end
    
        if solve_opt==0
            lambda_all = UHmat\(LHmat\Hrhs);
        elseif solve_opt==0.5
            lambda_all = UHmat\(LHmat\(PHmat*Hrhs));
        elseif solve_opt==1
            lambda_all = Hmat\Hrhs;
        elseif solve_opt==3
            lambda_all = invHmat*Hrhs;
        else
            [lambda_all,~]=pcg(Hmat,Hrhs,TOL,MAXIT);
        end
        ElapsedTime.MTS_3step = ElapsedTime.MTS_3step + toc;
        lambdaj = reshape(lambda_all,nI,I.pI);
        if step4a_opt == 2 || step4b_opt == 2; lambda0 = lambdam; end
        if LtypeNum == 1
            lambdam = [lambdam, lambdaj]*WLambda;
            % lambdam = lambda_all(end-nI+1:end); 
        else
            lambdajcell = cell(LtypeNum,1);
            ct = 0;
            for icell = 1:LtypeNum
                cts = ct + 1;
                ct = ct + I.pIcell{icell};
                lambdajcell{icell} = lambdaj(:,cts:ct);
                lambdam((icell-1)*nI+1:icell*nI,1) = [lambdam((icell-1)*nI+1:icell*nI,1) lambdajcell{icell}]*WLambda{icell};            
            end
        end
        
    
        %%% 4th step: z'=-Y*lambda
        % Update subdomain A
        if step4a_opt == 1        
            if  ParaA.show_sub_stage_opt == 0
                tic
                aa = aabar - Yaa*lambda_all;
                va = vabar - Yva*lambda_all;
                da = dabar - Yda*lambda_all;
                ElapsedTime.MTS_4step_A = ElapsedTime.MTS_4step_A + toc;
            else
                tic
                aa_allall = aabar_allall - permute(pagemtimes(Yaa_allall,lambda_all),[1 3 2]);
                va_allall = vabar_allall - permute(pagemtimes(Yva_allall,lambda_all),[1 3 2]);
                da_allall = dabar_allall - permute(pagemtimes(Yda_allall,lambda_all),[1 3 2]);
                ElapsedTime.MTS_4step_A = ElapsedTime.MTS_4step_A + toc;
                aa = aa_allall(:,end); va = va_allall(:,end); da = da_allall(:,end);
            end
        else
            [da,va,aa,fa,Time_a_loop,da_int,va_int,aa_int] = ...
                feval(strcat(TI_typeA,'_loop'),ParaA,dta, ... % parameters / time step size
                MatA, ... % Matrix
                Ma,Da,Ka, ... % Matrix
                Set_load_A,Load_A, ...% Force function
                nwAcaT*lambda0 - WAcaT*lambda_all,...%Force value
                da,va,aa,fa,step, ... % current state
                solve_opt, TOL, MAXIT);
            ElapsedTime.MTS_4step_A = ElapsedTime.MTS_4step_A + Time_a_loop;
            if CC_interp_type == 2 || CC_interp_type == 6 || ParaA.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                da_allall = reshape([da_int; da],[na,ParaA.p]);
                va_allall = reshape([va_int; va],[na,ParaA.p]);
                aa_allall = reshape([aa_int; aa],[na,ParaA.p]);
            end
        end
        % Update subdomain B
        if step4b_opt == 1        
            if  ParaB.show_sub_stage_opt == 0
                tic
                abj = abbar_all - permute(pagemtimes(Yab_all,lambda_all),[1 3 2]);
                vbj = vbbar_all - permute(pagemtimes(Yvb_all,lambda_all),[1 3 2]);
                dbj = dbbar_all - permute(pagemtimes(Ydb_all,lambda_all),[1 3 2]);
                ElapsedTime.MTS_4step_B = ElapsedTime.MTS_4step_B + toc; 
                ab = abj(:,end);    vb = vbj(:,end);    db = dbj(:,end);
            else
                tic
                abj_allall = abbar_allall - permute(pagemtimes(Yab_allall,lambda_all),[1 3 2]);
                vbj_allall = vbbar_allall - permute(pagemtimes(Yvb_allall,lambda_all),[1 3 2]);
                dbj_allall = dbbar_allall - permute(pagemtimes(Ydb_allall,lambda_all),[1 3 2]);
                ElapsedTime.MTS_4step_B = ElapsedTime.MTS_4step_B + toc;
                ab = abj_allall(:,end);    vb = vbj_allall(:,end);    db = dbj_allall(:,end);
            end    
        else
            for j=1:mAB
                [db,vb,ab,fb,Time_b_loop,db_int,vb_int,ab_int] = ...
                        feval(strcat(TI_typeB,'_loop'),ParaB,dtb, ... % parameters / time step size
                        MatB, ... % Matrix
                        Mb,Db,Kb, ... % Matrix
                        Set_load_B,Load_B, ...% Force function
                        Str(j).nwBcbT*lambda0 - Str(j).WBcbT*lambda_all,...%Force value
                        db,vb,ab,fb,(step-1)*mAB+j, ... % current state
                        solve_opt, TOL, MAXIT);
                ElapsedTime.MTS_4step_B = ElapsedTime.MTS_4step_B + Time_b_loop;
        
                if j==1
                    dbj = db;        vbj = vb;        abj = ab;
                    if CC_interp_type == 2 || CC_interp_type == 6 || ParaB.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                        dbj_allall = reshape([db_int; db],[nb,ParaB.p]);
                        vbj_allall = reshape([vb_int; vb],[nb,ParaB.p]);
                        abj_allall = reshape([ab_int; ab],[nb,ParaB.p]);
                    end
                else
                    dbj(:,j) = db;        vbj(:,j) = vb;        abj(:,j) = ab;
                    if CC_interp_type == 2 || CC_interp_type == 6 || ParaB.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                        dbj_allall(:,(j-1)*ParaB.p+(1:ParaB.p)) = reshape([db_int; db],[nb,ParaB.p]);
                        vbj_allall(:,(j-1)*ParaB.p+(1:ParaB.p)) = reshape([vb_int; vb],[nb,ParaB.p]);
                        abj_allall(:,(j-1)*ParaB.p+(1:ParaB.p)) = reshape([ab_int; ab],[nb,ParaB.p]);
                    end
                end
            end    
        end
    end

    %%% SAV stabilization
    if SAV.option
        tic;
        Gtotal = va'*(fa - Da*va) + vb'*(fb - Db*vb);
        Etotal = va'*Ma*va + da'*Ka*da + vb'*Mb*vb + db'*Kb*db;
        r = r / (1 - dta*Gtotal/(Etotal+SAV.c0));
        xi_old = xi; xi = r / (Etotal+SAV.c0);
        xijB = L0xiB*xi_old + LmxiB*xi;
        etaB = 1-(1-xijB).^upsilon;
        if ParaB.show_sub_stage_opt == 0
            abj = abj.*etaB; vbj = vbj.*etaB; dbj = dbj.*etaB;
        else
            abj_all = abj_all.*etaB; vbj_all = vbj_all.*etaB; dbj_all = dbj_all.*etaB;
        end
        if ParaA.show_sub_stage_opt == 0
            etam = etaB(end);
            aa = etam*aa; va = etam*va; da = etam*da;
        else
            xijA = L0xiA*xi_old + LmxiA*xi; 
            etaA = 1-(1-xijA).^upsilon;
            aa_all = aa_all.*etaA; va_all = va_all.*etaA; da_all = da_all.*etaA;
        end
        
        ElapsedTime.SAV = ElapsedTime.SAV + toc; 
        if ParaA.show_sub_stage_opt == 1
            aa = aa_all(:,end); va = va_all(:,end); da = da_all(:,end);
        end
        if ParaB.show_sub_stage_opt == 0
            ab = abj(:,end); vb = vbj(:,end); db = dbj(:,end);
        else
            ab = abj_all(:,end); vb = vbj_all(:,end); db = dbj_all(:,end);
        end
        
    end

    % Save the data   
    if mod(step,save_freq)==0
        cnt = cnt + 1;
        if ParaA.show_sub_stage_opt == 0
            da_history(cnt,:) = da(Nset_Save_da);
            va_history(cnt,:) = va(Nset_Save_va);
            aa_history(cnt,:) = aa(Nset_Save_aa);
        else
            for j = 1:ParaA.p
                posind = (cnt-2)*ParaA.p + 1 + j;
                da_history(posind,:) = da_allall(Nset_Save_da,j);
                va_history(posind,:) = va_allall(Nset_Save_va,j);
                aa_history(posind,:) = aa_allall(Nset_Save_aa,j);
            end
        end
        if ParaB.show_sub_stage_opt == 0
            for j=1:mAB
                posind = (cnt-2)*mAB + 1 + j;            
                db_history(posind,:) = dbj(Nset_Save_db,j);
                vb_history(posind,:) = vbj(Nset_Save_vb,j);
                ab_history(posind,:) = abj(Nset_Save_ab,j);            
            end
        else
            for j=1:mAB*ParaB.p
                posind = (cnt-2)*mAB*ParaB.p + 1 + j;    
                db_history(posind,:) = dbj_allall(Nset_Save_db,j);
                vb_history(posind,:) = vbj_allall(Nset_Save_vb,j);
                ab_history(posind,:) = abj_allall(Nset_Save_ab,j);            
            end
        end
        if LtypeNum == 1
            for ind = 1:I.pI
                posind = (cnt-2)*I.pI + 1 + ind;
                lambda_history(posind,:) = lambdaj(Nset_Save_lambda,ind);
            end
            % lambda_history(cnt,:) = lambdam(Nset_Save_lambda);
        else
            if endlambda_opt == 1
                posind = (cnt-2)*1 + 1 + ind;
                lambdam_temp = reshape(lambdam,nI,LtypeNum);
                lambda_history(posind,:) = sum(lambdam_temp(Nset_Save_lambda,:),2);
            else
                for ind =  1:length(I.gcellcommon)
                    posind = (cnt-2)*length(I.gcellcommon) + 1 + ind;
                    for icell = 1:LtypeNum
                        lambda_history(posind,:) = lambda_history(posind,:) + lambdajcell{icell}(Nset_Save_lambda,gcellindex{icell});
                    end
                end
            end
        end
    end
end
ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B;
ElapsedTime.MTS = ElapsedTime.A + ElapsedTime.B;
ElapsedTime.MTS_NN = ElapsedTime.A_NN + ElapsedTime.B_NN;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS + ElapsedTime.MTS_NN;