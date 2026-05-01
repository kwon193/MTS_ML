function [time_dta,time_dtb,time_dtc,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,dc_history,vc_history,ac_history,lambda_history,ElapsedTime] = ...
            Coupling_TI_schemes_3sub(TI_typeA, TI_typeB, TI_typeC, ParaA, ParaB, ParaC, I, SAV, ... % Types / Parameters
            mAB,mAC,dta,T, ... % time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,Mc,Dc,Kc,ca,cb,cc, ... % Matrix
            Set_load_A,Load_A,Set_load_B,Load_B,Set_load_C,Load_C, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,dc0,vc0,ac0,lambda0,fa0,fb0,fc0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_dc,Nset_Save_vc,Nset_Save_ac,Nset_Save_lambda,solve_opt, save_freq, recomput_L) % save data

%%%%%%%% Coupling any TI schemes for three subdomains
% S.B. Kwon (10/24/25)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 39+16; save_freq = 1; end
if nargin < 40+16; recomput_L = 0; end

if ~isfield(ParaA,'show_sub_stage_opt'); ParaA.show_sub_stage_opt = 0; end % 1: show / 0: off
if ~isfield(ParaB,'show_sub_stage_opt'); ParaB.show_sub_stage_opt = 0; end
if ~isfield(ParaC,'show_sub_stage_opt'); ParaC.show_sub_stage_opt = 0; end

caT = ca'; cbT = cb'; ccT = cc';

% Size of matrix
na = size(Ma,1); nb = size(Mb,1); nc = size(Mc,1); nI = size(ca,1);
lla = bandwidth(Ma); llb = bandwidth(Mb); llc = bandwidth(Mc);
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
if ParaC.p*llc > nI*I.pI
    step4c_opt = 1; % Y*lambda
else
    step4c_opt = 2; % solve eom
end

% Number of independent interpolations for Lambda
if ~isfield(I,'Ltype'); I.Ltype = 'Polynomial'; end
if iscell(I.Ltype)
    LtypeNum = length(I.Ltype); 
else
    LtypeNum = 1;
end

% Time step	
dtb = dta/mAB; dtc = dta/mAC;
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
if ParaC.show_sub_stage_opt == 0
    time_dtc = [0; reshape((((save_freq:save_freq:num_t)'*dta-dta)+(1:mAC)*dtc)',[],1)];
else
    time_dtc = [0; reshape((((save_freq:save_freq:num_t)'*dta-dta)+reshape((1:mAC)-1+ParaC.g',1,[])*dtc)',[],1)];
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
dc_history = zeros(length(time_dtc),length(Nset_Save_dc));
vc_history = zeros(length(time_dtc),length(Nset_Save_vc));
ac_history = zeros(length(time_dtc),length(Nset_Save_ac));
lambda_history = zeros(length(time_lambda),length(Nset_Save_lambda));

cnt = 1;
da_history(cnt,:) = da0(Nset_Save_da);
va_history(cnt,:) = va0(Nset_Save_va);
aa_history(cnt,:) = aa0(Nset_Save_aa);
db_history(cnt,:) = db0(Nset_Save_db);
vb_history(cnt,:) = vb0(Nset_Save_vb);
ab_history(cnt,:) = ab0(Nset_Save_ab);
dc_history(cnt,:) = db0(Nset_Save_dc);
vc_history(cnt,:) = vb0(Nset_Save_vc);
ac_history(cnt,:) = ab0(Nset_Save_ac);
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

dc = dc0; vc = vc0; ac = ac0;
if issparse(Mc); fc = sparse(nc,1); else; fc = zeros(nc,1); end
fc(Set_load_C) = Load_C(0);
[MatC, ParaC, ~, ElapsedTime.Time_ini_C] = ...
            feval(strcat(TI_typeC,'_ini'),ParaC,dtc, ... % parameters / time step size
            Mc,Dc,Kc, ...
            solve_opt);

lambdam = lambda0;

% For interpolation for Lagrange multipliers
if ~isfield(I,'Ltype'); I.Ltype = 'Polynomial'; end
if iscell(I.Ltype)
    WLambda = cell(LtypeNum,1);
    for icell = 1:LtypeNum
        [WAcell,wAcell] = weights_L(I.Ltype{icell}, I.gcell{icell}, I.pIcell{icell}, 1, ParaA.p, ParaA.g, ParaA.alphaf);
        [WBcell,wBcell] = weights_L(I.Ltype{icell}, I.gcell{icell}, I.pIcell{icell}, mAB, ParaB.p, ParaB.g, ParaB.alphaf);
        [WCcell,wCcell] = weights_L(I.Ltype{icell}, I.gcell{icell}, I.pIcell{icell}, mAC, ParaC.p, ParaC.g, ParaC.alphaf);
        [WLcell,wLcell] = weights_L(I.Ltype{icell}, I.gcell{icell}, I.pIcell{icell}, 1, 1, 1, 1);
        WLambda{icell} = [wLcell; WLcell'];
        if icell == 1
            wA = wAcell;
            wB = wBcell;
            wC = wCcell;
            WA = WAcell;
            WB = WBcell;
            WC = WCcell;
        else
            wA = [wA, wAcell];
            wB = [wB, wBcell];
            wC = [wC, wCcell];
            WA = [WA, WAcell];
            WB = [WB, WBcell];
            WC = [WC, WCcell];
        end
    end
else
    [WA,wA] = weights_L(I.Ltype, I.g, I.pI, 1, ParaA.p, ParaA.g, ParaA.alphaf);
    [WB,wB] = weights_L(I.Ltype, I.g, I.pI, mAB, ParaB.p, ParaB.g, ParaB.alphaf);
    [WC,wC] = weights_L(I.Ltype, I.g, I.pI, mAC, ParaC.p, ParaC.g, ParaC.alphaf);
    [WL,wL] = weights_L(I.Ltype, I.g, I.pI, 1, 1, 1, 1);
    WLambda = [wL; WL'];
end


% For interpolation for Continuity conditions
[WhatA,whatA] = weights_B(I.Btype, I.ghat, I.pI, 1, ParaA.p, ParaA.g, dta);
[WhatB,whatB,CC_interp_type] = weights_B(I.Btype, I.ghat, I.pI, mAB, ParaB.p, ParaB.g, dtb);
[WhatC,whatC,CC_interp_type] = weights_B(I.Btype, I.ghat, I.pI, mAC, ParaC.p, ParaC.g, dtc);

I.B0A = I.B.*whatA; I.B0B = I.B.*whatB; I.B0C = I.B.*whatC;
if CC_interp_type == 0 || CC_interp_type == 3 % Simple Linear || Simple Average
    I.BmA = I.B.*WhatA;
    I.BmB = I.B.*WhatB;
    I.BmC = I.B.*WhatC;
elseif CC_interp_type == 1 || CC_interp_type == 4 || CC_interp_type == 5 % Polynomial || Mean Value || Piecewise_Linear
    I.BlA = I.B.*WhatA;
    for knd = 1:mAB
        I.BlB(:,:,knd) = I.B.*WhatB(:,knd);
    end
    for knd = 1:mAC
        I.BlC(:,:,knd) = I.B.*WhatC(:,knd);
    end
elseif CC_interp_type == 2 || CC_interp_type == 6 % Polynomial_include_stage || Piecewise_Linear_include_stage
    for knd = 1:ParaA.p
        I.BlA(:,:,knd) = I.B.*WhatA(:,knd);
    end
    for knd = 1:mAB*ParaB.p
        I.BlB(:,:,knd) = I.B.*WhatB(:,knd);
    end
    for knd = 1:mAC*ParaC.p
        I.BlC(:,:,knd) = I.B.*WhatC(:,knd);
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
Str(mAC).nwCccT = [];
Str(mAC).WCccT = [];
for j = 1:mAC
    Str(j).nwCccT = -kron(wC(:,j:mAC:end),ccT);
    Str(j).WCccT = kron(WC(:,:,j),ccT);
end
ElapsedTime.kron_ini = toc;

if SAV.option
    tic;
    Etotal = va'*Ma*va + da'*Ka*da + vb'*Mb*vb + db'*Kb*db + vc'*Mc*vc + dc'*Kc*dc;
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
    if ParaC.show_sub_stage_opt == 0
        LmxiC = (1:mAC)/mAC;
    else
        LmxiC = reshape((1:mAC)-1+ParaC.g',1,[])/mAC;
    end
    L0xiB = 1 - LmxiB;
    L0xiC = 1 - LmxiC;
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
% For subdomain C
Yac = zeros(nc,I.pI*nI);
Yvc = zeros(nc,I.pI*nI);
Ydc = zeros(nc,I.pI*nI);
for j=1:mAC
    [Ydc,Yvc,Yac,~,ElapsedTime.MTS_2step_C,Ydc_int,Yvc_int,Yac_int] = ...
            feval(strcat(TI_typeC,'_loop'),ParaC,dtc, ... % parameters / time step size
            MatC, ... % Matrix
            Mc,Dc,Kc, ... % Matrix
            1,@(t)0, ...% Force function
            Str(j).WCccT,...%Force value
            Ydc,Yvc,Yac,sparse(nc,1),0, ... % current state
            solve_opt, TOL, MAXIT);

    if j==1
        Ydc_all = Ydc;        Yvc_all = Yvc;        Yac_all = Yac;
        if CC_interp_type == 2 || CC_interp_type == 6 || ParaC.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
            Ydc_allall = pagetranspose(reshape([Ydc_int; Ydc]',[I.pI*nI,nc,ParaC.p]));
            Yvc_allall = pagetranspose(reshape([Yvc_int; Yvc]',[I.pI*nI,nc,ParaC.p]));
            Yac_allall = pagetranspose(reshape([Yac_int; Yac]',[I.pI*nI,nc,ParaC.p]));
        end
    else
        Ydc_all(:,:,j) = Ydc;        Yvc_all(:,:,j) = Yvc;        Yac_all(:,:,j) = Yac;
        if CC_interp_type == 2 || CC_interp_type == 6 || ParaC.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
            Ydc_allall(:,:,(j-1)*ParaC.p+(1:ParaC.p)) = pagetranspose(reshape([Ydc_int; Ydc]',[I.pI*nI,nc,ParaC.p]));
            Yvc_allall(:,:,(j-1)*ParaC.p+(1:ParaC.p)) = pagetranspose(reshape([Yvc_int; Yvc]',[I.pI*nI,nc,ParaC.p]));
            Yac_allall(:,:,(j-1)*ParaC.p+(1:ParaC.p)) = pagetranspose(reshape([Yac_int; Yac]',[I.pI*nI,nc,ParaC.p]));
        end
    end
end

% Construct Hmat matrix
tic;
B0A = kron(I.B0A,ca); B0B = kron(I.B0B,cb); B0C = kron(I.B0C,cc);
if CC_interp_type == 0 || CC_interp_type == 3 % Simple Linear || Simple Average
    BmA = kron(I.BmA,ca);
    BmB = kron(I.BmB,cb);
    BmC = kron(I.BmC,cc);
    Hmat = BmA*[Yaa; Yva; Yda] + BmB*[Yab; Yvb; Ydb] + BmC*[Yac; Yvc; Ydc];
elseif CC_interp_type == 1 || CC_interp_type == 4 || CC_interp_type == 5 % Polynomial || Mean Value || Piecewise_Linear
    BlA = kron(I.BlA,ca);
    BlB = zeros(I.pI*nI,3*nb,mAB);
    for ind = 1:mAB
        BlB(:,:,ind) = kron(I.BlB(:,:,ind),cb);
    end
    BlC = zeros(I.pI*nI,3*nc,mAC);
    for ind = 1:mAC
        BlC(:,:,ind) = kron(I.BlC(:,:,ind),cc);
    end
    Hmat = BlA*[Yaa; Yva; Yda] + sum(pagemtimes(BlB, [Yab_all; Yvb_all; Ydb_all]),3) + sum(pagemtimes(BlC, [Yac_all; Yvc_all; Ydc_all]),3);
elseif CC_interp_type == 2 || CC_interp_type == 6 % Polynomial_include_stage || Piecewise_Linear_include_stage
    BlA = zeros(I.pI*nI,3*na,ParaA.p);
    BlB = zeros(I.pI*nI,3*nb,mAB*ParaB.p);
    BlC = zeros(I.pI*nI,3*nc,mAC*ParaC.p);
    for ind = 1:ParaA.p
        BlA(:,:,ind) = kron(I.BlA(:,:,ind),ca);
    end
    for ind = 1:mAB*ParaB.p
        BlB(:,:,ind) = kron(I.BlB(:,:,ind),cb);
    end
    for ind = 1:mAC*ParaC.p
        BlC(:,:,ind) = kron(I.BlC(:,:,ind),cc);
    end
    Hmat = sum(pagemtimes(BlA, [Yaa_allall; Yva_allall; Yda_allall]),3) ...
         + sum(pagemtimes(BlB, [Yab_allall; Yvb_allall; Ydb_allall]),3) ...
         + sum(pagemtimes(BlC, [Yac_allall; Yvc_allall; Ydc_allall]),3);
end
if solve_opt==0 % LU
    [LHmat,UHmat]=lu(Hmat);
elseif solve_opt==0.5 % LUP
    [LHmat,UHmat,PHmat]=lu(Hmat);
elseif solve_opt==3
    invHmat=inv(Hmat);
end
ElapsedTime.MTS_2step_Hmat = toc;

if recomput_L == 1
    % Acceleration and Lambda Calculation
    tic
    Y0A = Ma\(ca');
    ElapsedTime.MTS_2step_A = ElapsedTime.MTS_2step_A + toc;
    tic
    Y0B = Mb\(cb');
    ElapsedTime.MTS_2step_B = ElapsedTime.MTS_2step_B + toc;
    tic
    Y0C = Mc\(cc');
    ElapsedTime.MTS_2step_C = ElapsedTime.MTS_2step_C + toc;
    tic
    H = (ca*Y0A+cb*Y0B+cc*Y0C);
    if solve_opt==0 % LU
        [LH,UH]=lu(H);
    elseif solve_opt==0.5 % LUP
        [LH,UH,PH]=lu(H);
    elseif solve_opt==3
        invH=inv(H);
    end
    ElapsedTime.MTS_2step_Hmat = ElapsedTime.MTS_2step_Hmat + toc;
end

% Time-stepping loop
ElapsedTime.MTS_1step_A = 0; ElapsedTime.MTS_1step_B = 0; ElapsedTime.MTS_1step_C = 0;
ElapsedTime.MTS_3step = 0;
ElapsedTime.MTS_4step_A = 0; ElapsedTime.MTS_4step_B = 0; ElapsedTime.MTS_4step_C = 0;
ElapsedTime.SAV = 0;
for step=1:num_t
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
    % For subdomain C
    for j=1:mAC
        if j==1; dcbar = dc; vcbar = vc; acbar = ac; end
        [dcbar,vcbar,acbar,fc,Time_cbar_loop,dcbar_int,vcbar_int,acbar_int] = ...
                feval(strcat(TI_typeC,'_loop'),ParaC,dtc, ... % parameters / time step size
                MatC, ... % Matrix
                Mc,Dc,Kc, ... % Matrix
                Set_load_C,Load_C, ...% Force function
                Str(j).nwCccT*lambdam,...%Force value
                dcbar,vcbar,acbar,fc,(step-1)*mAC+j, ... % current state
                solve_opt, TOL, MAXIT);
        ElapsedTime.MTS_1step_C = ElapsedTime.MTS_1step_C + Time_cbar_loop;

        if j==1
            dcbar_all = dcbar;        vcbar_all = vcbar;        acbar_all = acbar;
            if CC_interp_type == 2 || CC_interp_type == 6 || ParaC.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                dcbar_allall = reshape([dcbar_int; dcbar],[nc,ParaC.p]);
                vcbar_allall = reshape([vcbar_int; vcbar],[nc,ParaC.p]);
                acbar_allall = reshape([acbar_int; acbar],[nc,ParaC.p]);
            end
        else
            dcbar_all(:,j) = dcbar;        vcbar_all(:,j) = vcbar;        acbar_all(:,j) = acbar;
            if CC_interp_type == 2 || CC_interp_type == 6 || ParaC.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                dcbar_allall(:,(j-1)*ParaC.p+(1:ParaC.p)) = reshape([dcbar_int; dcbar],[nc,ParaC.p]);
                vcbar_allall(:,(j-1)*ParaC.p+(1:ParaC.p)) = reshape([vcbar_int; vcbar],[nc,ParaC.p]);
                acbar_allall(:,(j-1)*ParaC.p+(1:ParaC.p)) = reshape([acbar_int; acbar],[nc,ParaC.p]);
            end
        end
    end

    tic
    %%% 3rd step: BY labmda = -FI + B zbar         
    % Calculate Lagrange multipliers
    % Construct Hrhs vector
    if CC_interp_type == 0 || CC_interp_type == 3 % Simple Linear || Simple Average
        Hrhs = BmA*[aabar; vabar; dabar] + BmB*[abbar; vbbar; dbbar] + BmC*[acbar; vcbar; dcbar] ...
            + B0A*[aa; va; da] + B0B*[ab; vb; db] + B0C*[ac; vc; dc];
    elseif CC_interp_type == 1 || CC_interp_type == 4 || CC_interp_type == 5 % Polynomial || Mean Value || Piecewise_Linear
        Hrhs = BlA*[aabar; vabar; dabar] + sum(pagemtimes(BlB, permute([abbar_all; vbbar_all; dbbar_all],[1 3 2])),3) + sum(pagemtimes(BlC, permute([acbar_all; vcbar_all; dcbar_all],[1 3 2])),3) ...
            + B0A*[aa; va; da] + B0B*[ab; vb; db] + B0C*[ac; vc; dc];
    elseif CC_interp_type == 2 || CC_interp_type == 6 % Polynomial_include_stage || Piecewise_Linear_include_stage
        Hrhs = sum(pagemtimes(BlA, permute([aabar_allall; vabar_allall; dabar_allall],[1 3 2])),3) ...
            + sum(pagemtimes(BlB, permute([abbar_allall; vbbar_allall; dbbar_allall],[1 3 2])),3) ...
            + sum(pagemtimes(BlC, permute([acbar_allall; vcbar_allall; dcbar_allall],[1 3 2])),3) ...
            + B0A*[aa; va; da] + B0B*[ab; vb; db] + B0C*[ac; vc; dc];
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
    if step4a_opt == 2 || step4b_opt == 2 || step4c_opt == 2; lambda0 = lambdam; end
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
    % Update subdomain C
    if step4c_opt == 1        
        if  ParaC.show_sub_stage_opt == 0
            tic
            acj = acbar_all - permute(pagemtimes(Yac_all,lambda_all),[1 3 2]);
            vcj = vcbar_all - permute(pagemtimes(Yvc_all,lambda_all),[1 3 2]);
            dcj = dcbar_all - permute(pagemtimes(Ydc_all,lambda_all),[1 3 2]);
            ElapsedTime.MTS_4step_C = ElapsedTime.MTS_4step_C + toc; 
            ac = acj(:,end);    vc = vcj(:,end);    dc = dcj(:,end);
        else
            tic
            acj_allall = acbar_allall - permute(pagemtimes(Yac_allall,lambda_all),[1 3 2]);
            vcj_allall = vcbar_allall - permute(pagemtimes(Yvc_allall,lambda_all),[1 3 2]);
            dcj_allall = dcbar_allall - permute(pagemtimes(Ydc_allall,lambda_all),[1 3 2]);
            ElapsedTime.MTS_4step_C = ElapsedTime.MTS_4step_C + toc;
            ac = acj_allall(:,end);    vc = vcj_allall(:,end);    dc = dcj_allall(:,end);
        end    
    else
        for j=1:mAC
            [dc,vc,ac,fc,Time_c_loop,dc_int,vc_int,ac_int] = ...
                    feval(strcat(TI_typeC,'_loop'),ParaC,dtc, ... % parameters / time step size
                    MatC, ... % Matrix
                    Mc,Dc,Kc, ... % Matrix
                    Set_load_C,Load_C, ...% Force function
                    Str(j).nwCccT*lambda0 - Str(j).WCccT*lambda_all,...%Force value
                    dc,vc,ac,fc,(step-1)*mAC+j, ... % current state
                    solve_opt, TOL, MAXIT);
            ElapsedTime.MTS_4step_C = ElapsedTime.MTS_4step_C + Time_c_loop;
    
            if j==1
                dcj = dc;        vcj = vc;        acj = ac;
                if CC_interp_type == 2 || CC_interp_type == 6 || ParaC.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                    dcj_allall = reshape([dc_int; dc],[nc,ParaC.p]);
                    vcj_allall = reshape([vc_int; vc],[nc,ParaC.p]);
                    acj_allall = reshape([ac_int; ac],[nc,ParaC.p]);
                end
            else
                dcj(:,j) = dc;        vcj(:,j) = vc;        acj(:,j) = ac;
                if CC_interp_type == 2 || CC_interp_type == 6 || ParaC.show_sub_stage_opt == 1 % Polynomial_include_stage || Piecewise_Linear_include_stage
                    dcj_allall(:,(j-1)*ParaC.p+(1:ParaC.p)) = reshape([dc_int; dc],[nc,ParaC.p]);
                    vcj_allall(:,(j-1)*ParaC.p+(1:ParaC.p)) = reshape([vc_int; vc],[nc,ParaC.p]);
                    acj_allall(:,(j-1)*ParaC.p+(1:ParaC.p)) = reshape([ac_int; ac],[nc,ParaC.p]);
                end
            end
        end    
    end

    if recomput_L == 1
        % Acceleration and Lambda Calculation
        tic
        aa0 = Ma\(fa-Da*va-Ka*da); % This is a0A_bar
        ElapsedTime.MTS_4step_A = ElapsedTime.MTS_4step_A + toc;
        tic
        ab0 = Mb\(fb-Db*vb-Kb*db); % This is a0B_bar
        ElapsedTime.MTS_4step_B = ElapsedTime.MTS_4step_B + toc;
        tic
        ac0 = Mc\(fc-Dc*vc-Kc*dc); % This is a0C_bar
        ElapsedTime.MTS_4step_C = ElapsedTime.MTS_4step_C + toc;
        Hrhs = ca*aa0 + cb*ab0 + cc*ac0;
        if solve_opt==0
            lambdam = UH\(LH\Hrhs);
        elseif solve_opt==0.5
            lambdam = UH\(LH\(PH*Hrhs));
        elseif solve_opt==1
            lambdam = H\Hrhs;
        elseif solve_opt==3
            lambdam = invH*Hrhs;
        else
            [lambdam,~]=pcg(H,Hrhs,TOL,MAXIT);
        end
        ElapsedTime.MTS_3step = ElapsedTime.MTS_3step + toc;  
        tic
        aa = aa -Y0A*lambdam;
        ElapsedTime.MTS_4step_A = ElapsedTime.MTS_4step_A + toc;
        tic
        ab = ab -Y0B*lambdam;
        ElapsedTime.MTS_4step_B = ElapsedTime.MTS_4step_B + toc;
        tic
        ac = ac -Y0C*lambdam;
        ElapsedTime.MTS_4step_C = ElapsedTime.MTS_4step_C + toc;
    end

    %%% SAV stabilization
    if SAV.option
        tic;
        Gtotal = va'*(fa - Da*va) + vb'*(fb - Db*vb) + vc'*(fc - Dc*vc);
        Etotal = va'*Ma*va + da'*Ka*da + vb'*Mb*vb + db'*Kb*db + vc'*Mc*vc + dc'*Kc*dc;
        r = r / (1 - dta*Gtotal/(Etotal+SAV.c0));
        xi_old = xi; xi = r / (Etotal+SAV.c0);
        xijB = L0xiB*xi_old + LmxiB*xi;
        etaB = 1-(1-xijB).^upsilon;
        if ParaB.show_sub_stage_opt == 0
            abj = abj.*etaB; vbj = vbj.*etaB; dbj = dbj.*etaB;
        else
            abj_allall = abj_allall.*etaB; vbj_allall = vbj_allall.*etaB; dbj_allall = dbj_allall.*etaB;
        end
        xijC = L0xiC*xi_old + LmxiC*xi;
        etaC = 1-(1-xijC).^upsilon;
        if ParaC.show_sub_stage_opt == 0
            acj = acj.*etaC; vcj = vcj.*etaC; dcj = dcj.*etaC;
        else
            acj_allall = acj_allall.*etaC; vcj_allall = vcj_allall.*etaC; dcj_allall = dcj_allall.*etaC;
        end
        if ParaA.show_sub_stage_opt == 0
            etam = etaB(end);
            aa = etam*aa; va = etam*va; da = etam*da;
        else
            xijA = L0xiA*xi_old + LmxiA*xi; 
            etaA = 1-(1-xijA).^upsilon;
            aa_allall = aa_allall.*etaA; va_allall = va_allall.*etaA; da_allall = da_allall.*etaA;
        end
        
        ElapsedTime.SAV = ElapsedTime.SAV + toc; 
        if ParaA.show_sub_stage_opt == 1
            aa = aa_allall(:,end); va = va_allall(:,end); da = da_allall(:,end);
        end
        if ParaB.show_sub_stage_opt == 0
            ab = abj(:,end); vb = vbj(:,end); db = dbj(:,end);
        else
            ab = abj_allall(:,end); vb = vbj_allall(:,end); db = dbj_allall(:,end);
        end
        if ParaC.show_sub_stage_opt == 0
            ac = acj(:,end); vc = vcj(:,end); dc = dcj(:,end);
        else
            ac = acj_allall(:,end); vc = vcj_allall(:,end); dc = dcj_allall(:,end);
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
        if ParaC.show_sub_stage_opt == 0
            for j=1:mAC
                posind = (cnt-2)*mAC + 1 + j;            
                dc_history(posind,:) = dcj(Nset_Save_dc,j);
                vc_history(posind,:) = vcj(Nset_Save_vc,j);
                ac_history(posind,:) = acj(Nset_Save_ac,j);
            end
        else
            for j=1:mAC*ParaC.p
                posind = (cnt-2)*mAC*ParaC.p + 1 + j;    
                dc_history(posind,:) = dcj_allall(Nset_Save_dc,j);
                vc_history(posind,:) = vcj_allall(Nset_Save_vc,j);
                ac_history(posind,:) = acj_allall(Nset_Save_ac,j);            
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
ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B + ElapsedTime.Time_ini_C + ElapsedTime.kron_ini + ElapsedTime.SAV_ini;
ElapsedTime.MTS_1step = ElapsedTime.MTS_1step_A + ElapsedTime.MTS_1step_B + ElapsedTime.MTS_1step_C;
ElapsedTime.MTS_2step = ElapsedTime.MTS_2step_A + ElapsedTime.MTS_2step_B + ElapsedTime.MTS_2step_C + ElapsedTime.MTS_2step_Hmat;
ElapsedTime.MTS_4step = ElapsedTime.MTS_4step_A + ElapsedTime.MTS_4step_B + ElapsedTime.MTS_4step_C;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS_1step + ElapsedTime.MTS_2step + ElapsedTime.MTS_3step + ElapsedTime.MTS_4step + ElapsedTime.SAV;