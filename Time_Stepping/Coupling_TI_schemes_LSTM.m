function [time_dta,time_dtb,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,ElapsedTime] = ...
            Coupling_TI_schemes_LSTM(TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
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
caT = ca'; cbT = cb';

[~,Idof_A] = find(ca); [~,Idof_B] = find(cb);
Adof_A = (1:na)'; Adof_A(Idof_A) = []; Bdof_B = (1:nb)'; Bdof_B(Idof_B) = [];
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

% fa_A = repmat(fa0,1,length(time_dtb)); fb_A = repmat(fb0,1,length(time_dtb));
% fa_A(Set_load_A,:) = Load_A(time_dtb)';
% fb_A(Set_load_B,:) = Load_B(time_dtb)';
% f1N = full([fa_A(Set_load_A,:)', fb_A(Set_load_B,:)']);
f1N = fext(time_dtb);

ElapsedTime.MTS_NN = 0;
tic;
if NNnet.DataSet_opt == 8
    lambda_history = minibatchpredict(NNnet.net, (f1N-NNnet.muX)./NNnet.sigmaX, SequencePaddingDirection="left", ...
                    UniformOutput=false);
    lambda_history = lambda_history{1}.*NNnet.sigmaL+NNnet.muL;
elseif NNnet.DataSet_opt == 9
    dI_history = minibatchpredict(NNnet.net, (f1N-NNnet.muX)./NNnet.sigmaX, SequencePaddingDirection="left", ...
                    UniformOutput=false);
    dI_history = double(dI_history{1}).*NNnet.sigmaL+NNnet.muL;

end
ElapsedTime.MTS_NN = ElapsedTime.MTS_NN + toc;
% initial condition
da = da0; va = va0; aa = aa0;
if issparse(Ma); fa = sparse(na,1); else; fa = zeros(na,1); end
fa(Set_load_A) = Load_A(0);
if NNnet.DataSet_opt == 8
    [MatA, ParaA, ~, ElapsedTime.Time_ini_A] = ...
                feval(strcat(TI_typeA,'_ini'),ParaA,dta, ... % parameters / time step size
                Ma,Da,Ka, ...
                solve_opt);
elseif NNnet.DataSet_opt == 9
    [MatA, ParaA, ~, ElapsedTime.Time_ini_A] = ...
                feval(strcat(TI_typeA,'_ini'),ParaA,dta, ... % parameters / time step size
                Ma(Adof_A,Adof_A),Da(Adof_A,Adof_A),Ka(Adof_A,Adof_A), ...
                solve_opt);
end

db = db0; vb = vb0; ab = ab0;
if issparse(Mb); fb = sparse(nb,1); else; fb = zeros(nb,1); end
fb(Set_load_B) = Load_B(0);
if NNnet.DataSet_opt == 8
    [MatB, ParaB, ~, ElapsedTime.Time_ini_B] = ...
                feval(strcat(TI_typeB,'_ini'),ParaB,dtb, ... % parameters / time step size
                Mb,Db,Kb, ...
                solve_opt);
elseif NNnet.DataSet_opt == 9
    [MatB, ParaB, ~, ElapsedTime.Time_ini_B] = ...
                feval(strcat(TI_typeB,'_ini'),ParaB,dtb, ... % parameters / time step size
                Mb(Bdof_B,Bdof_B),Db(Bdof_B,Bdof_B),Kb(Bdof_B,Bdof_B), ...
                solve_opt);
end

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

    if NNnet.DataSet_opt == 8
        %%% Predict Lambda
        % For subdomain A
        lambdaA = zeros(ParaA.p*nI,1); fintA = zeros(ParaA.p*na,1);
        fa_pre = fa;
        tic;
        for ind = 1:ParaA.p
            time = (step-1+ParaA.g(ind))*dta;
            lambdaA(nI*(ind-1)+1:nI*ind) = interp1(time_dtb,lambda_history,time,'linear','extrap');
            fintA(na*(ind-1)+1:na*ind) = caT*lambdaA(nI*(ind-1)+1:nI*ind);
        end
        ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
        % For subdomain B 
        lambdaB = zeros(ParaB.p*nI,mAB); fintB = zeros(ParaB.p*nb,mAB);
        for j=1:mAB
            fb_pre = fb;
            tic;
            for ind = 1:ParaB.p
                time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
                lambdaB(nI*(ind-1)+1:nI*ind,j) = interp1(time_dtb,lambda_history,time,'linear','extrap');
                fintB(nb*(ind-1)+1:nb*ind,j) = cbT*lambdaB(nI*(ind-1)+1:nI*ind,j);
            end
            ElapsedTime.B_NN = ElapsedTime.B_NN + toc;
        end
    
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
    elseif NNnet.DataSet_opt == 9
        % For subdomain A
        fa_pre = fa;
        A_int_order = unique(na*((1:ParaA.p-1)-1)+Adof_A);
        if ParaA.g(end)~=1; error('check ParaA'); end
        for ind = 1:ParaA.p
            time = (step-1+ParaA.g(ind))*dta;
            dt = dta;
            dI = interp1(time_dtb,dI_history,time,'linear','extrap')';
            vI = (dI - da(Idof_A))/dt;
            aI = (vI - va(Idof_A))/dt;
            % aI = 2/dt^2*(dI-da(Idof_A)) - 2/dt*va(Idof_A) - aa(Idof_A);
            if ind == ParaA.p
                da(Idof_A) = dI;        va(Idof_A) = vI;        aa(Idof_A) = aI;
                fintAI((na-nI)*(ind-1)+1:(na-nI)*ind,1) = Ma(Adof_A,Idof_A)*aa(Idof_A) + Da(Adof_A,Idof_A)*va(Idof_A) + Ka(Adof_A,Idof_A)*da(Idof_A);
            else
                da_int(na*(ind-1)+Idof_A) = dI;
                va_int(na*(ind-1)+Idof_A) = vI;
                aa_int(na*(ind-1)+Idof_A) = aI;
                fintAI((na-nI)*(ind-1)+1:(na-nI)*ind,1) = Ma(Adof_A,Idof_A)*aa_int(na*(ind-1)+Idof_A) + Da(Adof_A,Idof_A)*va_int(na*(ind-1)+Idof_A) + Ka(Adof_A,Idof_A)*da_int(na*(ind-1)+Idof_A);
            end            
        end
        
        if ~isempty(Adof_A)    
            [da(Adof_A),va(Adof_A),aa(Adof_A),fa(Adof_A),Time_a_loop,da_int(A_int_order,:),va_int(A_int_order,:),aa_int(A_int_order,:)] = ...
                    feval(strcat(TI_typeA,'_loop'),ParaA,dta, ... % parameters / time step size
                    MatA, ... % Matrix
                    Ma(Adof_A,Adof_A),Da(Adof_A,Adof_A),Ka(Adof_A,Adof_A), ... % Matrix
                    ParaA.Set_load_AA,ParaA.Load_AA, ...% Force function
                    -fintAI,...%Force value
                    da(Adof_A),va(Adof_A),aa(Adof_A),fa_pre(Adof_A),step, ... % current state
                    solve_opt, TOL, MAXIT);    
            ElapsedTime.A = ElapsedTime.A + Time_a_loop;
        end
    
        if ParaA.show_sub_stage_opt == 1
            da_all = [da_int; da];
            va_all = [va_int; va];
            aa_all = [aa_int; aa];
        end

        % For subdomain B
        B_int_order = unique(nb*((1:ParaB.p-1)-1)+Bdof_B);
        if ParaB.g(end)~=1; error('check ParaB'); end
        for j=1:mAB
            fb_pre = fb;
            for ind = 1:ParaB.p
                time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
                dt = ParaB.g(ind)*dtb;
                fb(Set_load_B) = Load_B(time);
                dI = interp1(time_dtb,dI_history,time,'linear','extrap')';
                vI = (dI - db(Idof_B))/dt;
                aI = (vI - vb(Idof_B))/dt;
                % aI = 2/dt^2*(dI-db(Idof_B)) - 2/dt*vb(Idof_B) - ab(Idof_B);
                if ind == ParaB.p
                    db(Idof_B) = dI;                    vb(Idof_B) = vI;                    ab(Idof_B) = aI;
                    fintBI((nb-nI)*(ind-1)+1:(nb-nI)*ind,1) = Mb(Bdof_B,Idof_B)*ab(Idof_B) + Db(Bdof_B,Idof_B)*vb(Idof_B) + Kb(Bdof_B,Idof_B)*db(Idof_B);
                else
                    db_int(nb*(ind-1)+Idof_B) = dI;
                    vb_int(nb*(ind-1)+Idof_B) = vI;
                    ab_int(nb*(ind-1)+Idof_B) = aI;
                    fintBI((nb-nI)*(ind-1)+1:(nb-nI)*ind,1) = Mb(Bdof_B,Idof_B)*ab_int(nb*(ind-1)+Idof_B) + Db(Bdof_B,Idof_B)*vb_int(nb*(ind-1)+Idof_B) + Kb(Bdof_B,Idof_B)*db_int(nb*(ind-1)+Idof_B);
                end                
            end
            
            if ~isempty(Bdof_B)    
                [db(Bdof_B),vb(Bdof_B),ab(Bdof_B),fb(Bdof_B),Time_b_loop,db_int(B_int_order,:),vb_int(B_int_order,:),ab_int(B_int_order,:)] = ...
                        feval(strcat(TI_typeB,'_loop'),ParaB,dtb, ... % parameters / time step size
                        MatB, ... % Matrix
                        Mb(Bdof_B,Bdof_B),Db(Bdof_B,Bdof_B),Kb(Bdof_B,Bdof_B), ... % Matrix
                        ParaB.Set_load_BB,ParaB.Load_BB, ...% Force function
                        -fintBI,...%Force value
                        db(Bdof_B),vb(Bdof_B),ab(Bdof_B),fb_pre(Bdof_B),(step-1)*mAB+j, ... % current state
                        solve_opt, TOL, MAXIT);    
                ElapsedTime.B = ElapsedTime.B + Time_b_loop;
            end

            lambda = fb(Idof_B) - cb*(Mb*ab + Db*vb + Kb*db);
        
            if j==1
                dbj = db;        vbj = vb;        abj = ab;  lambdaj = lambda;
                if ParaB.show_sub_stage_opt == 1
                    dbj_all = [db_int; db];
                    vbj_all = [vb_int; vb];
                    abj_all = [ab_int; ab];
                    lambdaj_all = [lambda_int; lambda];
                end
            else
                dbj(:,j) = db;        vbj(:,j) = vb;        abj(:,j) = ab;  lambdaj(:,j) = lambda;
                if ParaB.show_sub_stage_opt == 1
                    dbj_all(:,j) = [db_int; db];
                    vbj_all(:,j) = [vb_int; vb];
                    abj_all(:,j) = [ab_int; ab];
                    lambdaj_all(:,j) = [lambda_int; lambda];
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
                if NNnet.DataSet_opt == 9
                    lambda_history(posind,:) = lambdaj(Nset_Save_lambda,j);
                end
            end
        else
            for j=1:mAB*ParaB.p
                posind = (cnt-2)*mAB*ParaB.p + 1 + j;    
                db_history(posind,:) = dbj_all(((1:ParaB.p)-1)*nb+Nset_Save_db,j);
                vb_history(posind,:) = vbj_all(((1:ParaB.p)-1)*nb+Nset_Save_vb,j);
                ab_history(posind,:) = abj_all(((1:ParaB.p)-1)*nb+Nset_Save_ab,j);
                if NNnet.DataSet_opt == 9
                    lambda_history(postind,:) = lambdaj_all(((1:ParaB.p)-1)+nI+Nset_Save_lambda,j);
                end
            end
        end        
    end
end
ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B;
ElapsedTime.MTS = ElapsedTime.A + ElapsedTime.B;
ElapsedTime.MTS_NN = ElapsedTime.MTS_NN + ElapsedTime.A_NN + ElapsedTime.B_NN;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS + ElapsedTime.MTS_NN;