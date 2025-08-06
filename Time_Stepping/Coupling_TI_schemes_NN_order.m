function [time_dta,time_dtb,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,ElapsedTime] = ...
            Coupling_TI_schemes_NN_order(TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
            mAB,dta,T, ... % time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
            NNnet, ... % Neural Network
            fext,Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt, save_freq, recomput_L) % save data

%%%%%%%% Coupling any TI schemes for two subdomains
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 41; save_freq = 1; end
if nargin < 42; recomput_L = 0; end

if ~isfield(ParaA,'show_sub_stage_opt'); ParaA.show_sub_stage_opt = 0; end % 1: show / 0: off
if ~isfield(ParaB,'show_sub_stage_opt'); ParaB.show_sub_stage_opt = 0; end


% Size of matrix
na = size(Ma,1); nb = size(Mb,1); nI = size(ca,1);
caT = ca'; cbT = cb';

[~,Idof_A] = find(ca); [~,Idof_B] = find(cb);
Adof_A = (1:na)'; Adof_A(Idof_A) = []; Bdof_B = (1:nb)'; Bdof_B(Idof_B) = [];
Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';
MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode;
MInode = (MIanode.*MIbnode)./(MIanode+MIbnode);

caI = full(diag(ca(1:nI,Idof_A(1:nI))));
cbI = full(diag(cb(1:nI,Idof_B(1:nI))));

% check if matrix is symmetric and positive definite
try chol(Ka);
    PDMat_a = 1; % positive definite matrix
catch ME
    PDMat_a = 0; % semi-positive definite matrix
end
try chol(Kb);
    PDMat_b = 1; % positive definite matrix
catch ME
    PDMat_b = 0; % semi-positive definite matrix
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
if PDMat_b
    time_lambda = time_dtb;
else
    time_lambda = time_dta;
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

% initial condition
da = da0; va = va0; aa = aa0;
if issparse(Ma); fa = sparse(na,1); else; fa = zeros(na,1); end
fa(Set_load_A) = Load_A(0);
if PDMat_a
    [MatA, ParaA, ~, ElapsedTime.Time_ini_A] = ...
                feval(strcat(TI_typeA,'_ini'),ParaA,dta, ... % parameters / time step size
                Ma,Da,Ka, ...
                solve_opt);
else
    [MatA, ParaA, ~, ElapsedTime.Time_ini_A] = ...
                feval(strcat(TI_typeA,'_ini'),ParaA,dta, ... % parameters / time step size
                Ma(Adof_A,Adof_A),Da(Adof_A,Adof_A),Ka(Adof_A,Adof_A), ...
                solve_opt);
end

db = db0; vb = vb0; ab = ab0;
if issparse(Mb); fb = sparse(nb,1); else; fb = zeros(nb,1); end
fb(Set_load_B) = Load_B(0);
if PDMat_b
    [MatB, ParaB, ~, ElapsedTime.Time_ini_B] = ...
                feval(strcat(TI_typeB,'_ini'),ParaB,dtb, ... % parameters / time step size
                Mb,Db,Kb, ...
                solve_opt);
else
    [MatB, ParaB, ~, ElapsedTime.Time_ini_B] = ...
                feval(strcat(TI_typeB,'_ini'),ParaB,dtb, ... % parameters / time step size
                Mb(Bdof_B,Bdof_B),Db(Bdof_B,Bdof_B),Kb(Bdof_B,Bdof_B), ...
                solve_opt);
end

lambda0A = lambda0;
lambda0B = lambda0;
% lambda0Aold = lambda0;
% lambda0Bold = lambda0;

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

% Time-stepping loop
ElapsedTime.A = 0; ElapsedTime.B = 0;
ElapsedTime.A_NN = 0; ElapsedTime.B_NN = 0;

for step=1:num_t
    dam1 = da0; vam1 = va0; aam1 = aa0;
    dbm1 = db0; vbm1 = vb0; abm1 = ab0;
    da0 = da; va0 = va; aa0 = aa;
    db0 = db; vb0 = vb; ab0 = ab;
    %%% Predict Lambda
    if PDMat_a
        % For subdomain A
        lambdaA = zeros(ParaA.p*nI,1); fintA = zeros(ParaA.p*na,1);
        fa_pre = fa;
        tic;
        for ind = 1:ParaA.p
            time = (step-1+ParaA.g(ind))*dta;
            fa(Set_load_A) = Load_A(time); fb(Set_load_B) = Load_B(time);
            dt = ParaA.g(ind)*dta;   
            lambdaA(nI*(ind-1)+1:nI*ind) = NN_lambda(NNnet,da,va,aa,db,vb,ab,lambda0A,fa,fb,dt,MIanode,MIbnode,MInode,caI,cbI,Idof_A,Idof_B,nI,dam1,vam1,aam1,dbm1,vbm1,abm1);
            fintA(na*(ind-1)+1:na*ind) = caT*lambdaA(nI*(ind-1)+1:nI*ind);
        end
        ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
        lambda0A = lambdaA(end-nI+1:end);
        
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
    end
    if PDMat_b
        % For subdomain B 
        lambdaB = zeros(ParaB.p*nI,mAB); fintB = zeros(ParaB.p*nb,mAB);
        for j=1:mAB
            fb_pre = fb;
            tic;
            for ind = 1:ParaB.p
                time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
                fa(Set_load_A) = Load_A(time); fb(Set_load_B) = Load_B(time);            
                dt = (j-1+ParaB.g(ind))*dtb;            
                lambdaB(nI*(ind-1)+1:nI*ind,j) = NN_lambda(NNnet,da,va,aa,db,vb,ab,lambda0B,fa,fb,dt,MIanode,MIbnode,MInode,caI,cbI,Idof_A,Idof_B,nI,dam1,vam1,aam1,dbm1,vbm1,abm1);
                fintB(nb*(ind-1)+1:nb*ind,j) = cbT*lambdaB(nI*(ind-1)+1:nI*ind,j);
            end
            ElapsedTime.B_NN = ElapsedTime.B_NN + toc;
        end
        lambda0B = lambdaB(end-nI+1:end,end);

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
    end
    if ~PDMat_a
        % For subdomain A
        fa_pre = fa;
        A_int_order = unique(na*((1:ParaA.p-1)-1)+Adof_A);
        [Set_load_AA,ic] = find(Set_load_A==Adof_A); Load_AA = Load_A(ic);
        if ParaA.g(end)~=1; error('check ParaA'); end
        for ind = 1:ParaA.p
            time = (step-1+ParaA.g(ind))*dta;
            if ind == ParaA.p
                da(Idof_A) = dbj(Idof_B,end);        va(Idof_A) = vbj(Idof_B,end);        aa(Idof_A) = abj(Idof_B,end);
                fintAI((na-nI)*(ind-1)+1:(na-nI)*ind,1) = Ma(Adof_A,Idof_A)*aa(Idof_A) + Da(Adof_A,Idof_A)*va(Idof_A) + Ka(Adof_A,Idof_A)*da(Idof_A);
            else
                da_int(na*(ind-1)+Idof_A) = interp1((step-1)+(0:mAB)'*dtb,[db0, dbj]',time)';
                va_int(na*(ind-1)+Idof_A) = interp1((step-1)+(0:mAB)'*dtb,[vb0, vbj]',time)';
                aa_int(na*(ind-1)+Idof_A) = interp1((step-1)+(0:mAB)'*dtb,[ab0, abj]',time)';
                fintAI((na-nI)*(ind-1)+1:(na-nI)*ind,1) = Ma(Adof_A,Idof_A)*aa_int(na*(ind-1)+Idof_A) + Da(Adof_A,Idof_A)*va_int(na*(ind-1)+Idof_A) + Ka(Adof_A,Idof_A)*da_int(na*(ind-1)+Idof_A);
            end            
        end
        
        [da(Adof_A),va(Adof_A),aa(Adof_A),fa(Adof_A),Time_a_loop,da_int(A_int_order,:),va_int(A_int_order,:),aa_int(A_int_order,:)] = ...
                feval(strcat(TI_typeA,'_loop'),ParaA,dta, ... % parameters / time step size
                MatA, ... % Matrix
                Ma(Adof_A,Adof_A),Da(Adof_A,Adof_A),Ka(Adof_A,Adof_A), ... % Matrix
                Set_load_AA,Load_AA, ...% Force function
                -fintAI,...%Force value
                da(Adof_A),va(Adof_A),aa(Adof_A),fa_pre(Adof_A),step, ... % current state
                solve_opt, TOL, MAXIT);    
        ElapsedTime.A = ElapsedTime.A + Time_a_loop;
    
        if ParaA.show_sub_stage_opt == 1
            da_all = [da_int; da];
            va_all = [va_int; va];
            aa_all = [aa_int; aa];
        end
    end
    if ~PDMat_b
        % For subdomain B
        B_int_order = unique(nb*((1:ParaB.p-1)-1)+Bdof_B);
        [Set_load_BB,ic] = find(Set_load_B==Bdof_B); Load_BB = Load_B;
        if ParaB.g(end)~=1; error('check ParaB'); end
        for j=1:mAB
            fb_pre = fb;
            for ind = 1:ParaB.p
                time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
                if ind == ParaB.p
                    if j == mAB
                        db(Idof_B) = da(Idof_A);                    vb(Idof_B) = va(Idof_A);                    ab(Idof_B) = aa(Idof_A);
                    else
                        db(Idof_B) = interp1((step-1)+(0:1)'*dta,[da0, da]',time)';
                        vb(Idof_B) = interp1((step-1)+(0:1)'*dta,[va0, va]',time)';
                        ab(Idof_B) = interp1((step-1)+(0:1)'*dta,[aa0, aa]',time)';
                    end
                    fintBI((nb-nI)*(ind-1)+1:(nb-nI)*ind,1) = Mb(Bdof_B,Idof_B)*ab(Idof_B) + Db(Bdof_B,Idof_B)*vb(Idof_B) + Kb(Bdof_B,Idof_B)*db(Idof_B);
                else
                    db_int(nb*(ind-1)+Idof_B) = interp1((step-1)+(0:1)'*dta,[da0, da]',time)';
                    vb_int(nb*(ind-1)+Idof_B) = interp1((step-1)+(0:1)'*dta,[va0, va]',time)';
                    ab_int(nb*(ind-1)+Idof_B) = interp1((step-1)+(0:1)'*dta,[aa0, aa]',time)';
                    fintBI((nb-nI)*(ind-1)+1:(nb-nI)*ind,1) = Mb(Bdof_B,Idof_B)*ab_int(nb*(ind-1)+Idof_B) + Db(Bdof_B,Idof_B)*vb_int(nb*(ind-1)+Idof_B) + Kb(Bdof_B,Idof_B)*db_int(nb*(ind-1)+Idof_B);
                end                
            end
            
            [db(Bdof_B),vb(Bdof_B),ab(Bdof_B),fb(Bdof_B),Time_b_loop,db_int(B_int_order,:),vb_int(B_int_order,:),ab_int(B_int_order,:)] = ...
                    feval(strcat(TI_typeB,'_loop'),ParaB,dtb, ... % parameters / time step size
                    MatB, ... % Matrix
                    Mb(Bdof_B,Bdof_B),Db(Bdof_B,Bdof_B),Kb(Bdof_B,Bdof_B), ... % Matrix
                    Set_load_BB,Load_BB, ...% Force function
                    -fintBI,...%Force value
                    db(Bdof_B),vb(Bdof_B),ab(Bdof_B),fb_pre(Bdof_B),(step-1)*mAB+j, ... % current state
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
    end


    % Save the data   
    if mod(step,save_freq)==0
        cnt = cnt + 1;
        if ParaA.show_sub_stage_opt == 0
            da_history(cnt,:) = da(Nset_Save_da);
            va_history(cnt,:) = va(Nset_Save_va);
            aa_history(cnt,:) = aa(Nset_Save_aa);
            if PDMat_a
                lambda_history(cnt,:) = lambdaA(Nset_Save_lambda);
            end
        else
            for j = 1:ParaA.p
                posind = (cnt-2)*ParaA.p + 1 + j;
                da_history(posind,:) = da_all(((1:ParaA.p)-1)*na+Nset_Save_da,j);
                va_history(posind,:) = va_all(((1:ParaA.p)-1)*na+Nset_Save_va,j);
                aa_history(posind,:) = aa_all(((1:ParaA.p)-1)*na+Nset_Save_aa,j);
                if PDMat_a
                    lambda_history(posind,:) = lambdaA((ParaA.p-1)*nI+Nset_Save_lambda,j);
                end
            end
        end
        if ParaB.show_sub_stage_opt == 0
            for j=1:mAB
                posind = (cnt-2)*mAB + 1 + j;            
                db_history(posind,:) = dbj(Nset_Save_db,j);
                vb_history(posind,:) = vbj(Nset_Save_vb,j);
                ab_history(posind,:) = abj(Nset_Save_ab,j);
                if PDMat_b
                    lambda_history(posind,:) = lambdaB((ParaB.p-1)*nI+Nset_Save_lambda,j);
                end
            end
        else
            for j=1:mAB*ParaB.p
                posind = (cnt-2)*mAB*ParaB.p + 1 + j;    
                db_history(posind,:) = dbj_all(((1:ParaB.p)-1)*nb+Nset_Save_db,j);
                vb_history(posind,:) = vbj_all(((1:ParaB.p)-1)*nb+Nset_Save_vb,j);
                ab_history(posind,:) = abj_all(((1:ParaB.p)-1)*nb+Nset_Save_ab,j);
                if PDMat_b
                    lambda_history(posind,:) = lambdaB(((1:ParaB.p)-1)*nI+Nset_Save_lambda,j);
                end
            end
        end        
    end
end
ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B;
ElapsedTime.MTS = ElapsedTime.A + ElapsedTime.B;
ElapsedTime.MTS_NN = ElapsedTime.A_NN + ElapsedTime.B_NN;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS + ElapsedTime.MTS_NN;
end