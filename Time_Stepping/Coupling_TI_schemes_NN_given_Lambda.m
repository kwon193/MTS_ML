function [time_dta,time_dtb,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,ElapsedTime] = ...
            Coupling_TI_schemes_NN_given_Lambda(TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
            mAB,dta,T, ... % time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
            NNnet, ... % Neural Network for Lagrange mutilpliers
            given_lambda, ... % Known lambda
            fext,Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt, save_freq) % save data

%%%%%%%% Coupling any TI schemes for two subdomains
% for testing 'Coupling_TI_schemes_NN.m'
% only check NN
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 42; save_freq = 1; end

if ~isfield(ParaA,'show_sub_stage_opt'); ParaA.show_sub_stage_opt = 0; end % 1: show / 0: off
if ~isfield(ParaB,'show_sub_stage_opt'); ParaB.show_sub_stage_opt = 0; end

% Size of matrix
na = size(Ma,1); nb = size(Mb,1); nI = size(ca,1);
caT = ca'; cbT = cb';

[~,Idof_A] = find(ca); [~,Idof_B] = find(cb);
Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';
MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode;
MInode = (MIanode.*MIbnode)./(MIanode+MIbnode);

caI = full(diag(ca(1:nI,Idof_A(1:nI))));
cbI = full(diag(cb(1:nI,Idof_B(1:nI))));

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
time_lambda = time_dtb;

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


% Time-stepping loop
ElapsedTime.A = 0; ElapsedTime.B = 0;
ElapsedTime.A_NN = 0; ElapsedTime.B_NN = 0;
ElapsedTime.SAV = 0;

fa_pre = fa; fb_pre = fb;
for step=1:num_t
    dam1 = da; vam1 = va; aam1 = aa;
    dbm1 = db; vbm1 = vb; abm1 = ab;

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
        % fintA(na*(ind-1)+1:na*ind) = caT*lambdaA(nI*(ind-1)+1:nI*ind);
        fintA(na*(ind-1)+1:na*ind) = caT*given_lambda(step+1,:)';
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
            % fintB(nb*(ind-1)+1:nb*ind,j) = cbT*lambdaB(nI*(ind-1)+1:nI*ind,j);
            fintB(nb*(ind-1)+1:nb*ind,j) = cbT*given_lambda(step+1,:)';
        end
        ElapsedTime.B_NN = ElapsedTime.B_NN + toc;
    end
    lambda0B = lambdaB(end-nI+1:end,end);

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
                da_history(posind,:) = da_all(((1:ParaA.p)-1)*na+Nset_Save_da,j);
                va_history(posind,:) = va_all(((1:ParaA.p)-1)*na+Nset_Save_va,j);
                aa_history(posind,:) = aa_all(((1:ParaA.p)-1)*na+Nset_Save_aa,j);
            end
        end
        if ParaB.show_sub_stage_opt == 0
            for j=1:mAB
                posind = (cnt-2)*mAB + 1 + j;            
                db_history(posind,:) = dbj(Nset_Save_db,j);
                vb_history(posind,:) = vbj(Nset_Save_vb,j);
                ab_history(posind,:) = abj(Nset_Save_ab,j);
                lambda_history(posind,:) = lambdaB((ParaB.p-1)*nI+Nset_Save_lambda,j);
            end
        else
            for j=1:mAB*ParaB.p
                posind = (cnt-2)*mAB*ParaB.p + 1 + j;    
                db_history(posind,:) = dbj_all(((1:ParaB.p)-1)*nb+Nset_Save_db,j);
                vb_history(posind,:) = vbj_all(((1:ParaB.p)-1)*nb+Nset_Save_vb,j);
                ab_history(posind,:) = abj_all(((1:ParaB.p)-1)*nb+Nset_Save_ab,j);
                lambda_history(posind,:) = lambdaB(((1:ParaB.p)-1)*nI+Nset_Save_lambda,j);
            end
        end        
    end
end
ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B;
ElapsedTime.MTS = ElapsedTime.A + ElapsedTime.B;
ElapsedTime.MTS_NN = ElapsedTime.A_NN + ElapsedTime.B_NN;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS + ElapsedTime.MTS_NN;