function [time_dta,time_dtb,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,ElapsedTime] = ...
            ML_MTS_a(TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
            mAB,dta,T, ... % time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
            NNnet, ... % Neural Network for Lagrange mutilpliers
            fext,Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt, save_freq) % save data

%%%%%%%% Coupling any TI schemes for two subdomains
% ML -> acceleration on the interface
% TI -> solutions in subdomains
% S.B. Kwon (10/23/25)
% solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 41; save_freq = 1; end

if ~isfield(ParaA,'show_sub_stage_opt'); ParaA.show_sub_stage_opt = 0; end % 1: show / 0: off
if ~isfield(ParaB,'show_sub_stage_opt'); ParaB.show_sub_stage_opt = 0; end

%% No computation of Lagrange multipliers
time_lambda = [];
lambda_history = [];

%% Size of matrix
na = size(Ma,1); nb = size(Mb,1); nI = size(ca,1);
caT = ca'; cbT = cb';

[~,Idof_A] = find(ca); [~,Idof_B] = find(cb);
Adof_A = (1:na)'; Adof_A(Idof_A) = []; Bdof_B = (1:nb)'; Bdof_B(Idof_B) = [];
Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';
MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode;
MInode = (MIanode.*MIbnode)./(MIanode+MIbnode);

caI = full(diag(ca(1:nI,Idof_A(1:nI))));
cbI = full(diag(cb(1:nI,Idof_B(1:nI))));

%% Time step	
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

%% Initial matrix (Save data)
da_history = zeros(length(time_dta),length(Nset_Save_da));
va_history = zeros(length(time_dta),length(Nset_Save_va));
aa_history = zeros(length(time_dta),length(Nset_Save_aa));
db_history = zeros(length(time_dtb),length(Nset_Save_db));
vb_history = zeros(length(time_dtb),length(Nset_Save_vb));
ab_history = zeros(length(time_dtb),length(Nset_Save_ab));

cnt = 1;
da_history(cnt,:) = da0(Nset_Save_da);
va_history(cnt,:) = va0(Nset_Save_va);
aa_history(cnt,:) = aa0(Nset_Save_aa);
db_history(cnt,:) = db0(Nset_Save_db);
vb_history(cnt,:) = vb0(Nset_Save_vb);
ab_history(cnt,:) = ab0(Nset_Save_ab);

%% ML part (acceleration)
x_data = fext((0:dtb:T)');
tic;
aI_history = minibatchpredict(NNnet.net, NNnet.x_scale.*x_data + NNnet.x_trans, SequencePaddingDirection="left", ...
                UniformOutput=false,ExecutionEnvironment='auto');
aI_history = (double(aI_history{1}) - NNnet.y_trans)./NNnet.y_scale;
ElapsedTime.MTS_NN = toc;

%% Find velocity, displacement (Central difference)
switch 'TR'
    case 'TR' % Trapezoidal rule
        tic;
        vI_history=cumtrapz(aI_history)*dtb;
        ElapsedTime.MTS_v_his = toc;
        tic;
        dI_history=cumtrapz(vI_history)*dtb;
        ElapsedTime.MTS_d_his = toc;
    case 'CD'
        vI_history = zeros(size(aI_history));
        tic;
        vI_history(1,:) = (va0(Idof_A)+vb0(Idof_B))/2;
        vI_history(2,:) = vI_history(1,:) + dtb*aI_history(1,:);
        for ind = 2:num_t*mAB
            vI_history(ind+1,:) = vI_history(ind-1,:) + 2*dtb*aI_history(ind,:);
        end
        ElapsedTime.MTS_v_his = toc;
        dI_history = zeros(size(aI_history));
        tic;
        dI_history(1,:) = (da0(Idof_A)+db0(Idof_B))/2;
        dI_history(2,:) = dI_history(1,:) + dtb*vI_history(1,:);
        for ind = 2:num_t*mAB
            dI_history(ind+1,:) = dI_history(ind,:) + dtb*vI_history(ind,:);
        end
        ElapsedTime.MTS_d_his = toc;
    case 'Newmark'
        gamma = 0.5; beta = 0.25;
        vI_history = zeros(size(aI_history));
        tic;
        vI_history(1,:) = (va0(Idof_A)+vb0(Idof_B))/2;
        for ind = 1:num_t*mAB
            vI_history(ind+1,:) = vI_history(ind,:) + dtb*(1-gamma)*aI_history(ind,:)+dtb*gamma*aI_history(ind+1,:);
        end
        ElapsedTime.MTS_v_his = toc;
        dI_history = zeros(size(aI_history));
        tic;
        dI_history(1,:) = (da0(Idof_A)+db0(Idof_B))/2;
        for ind = 1:num_t*mAB
            dI_history(ind+1,:) = dI_history(ind,:) + dtb*vI_history(ind,:) + dtb^2/2*( (1-2*beta)*aI_history(ind,:) + 2*beta*aI_history(ind+1,:));
        end
        ElapsedTime.MTS_d_his = toc;
    case 'TD'
        vI_history = zeros(size(aI_history));
        tic;
        for ind = 1:nI
            vI_history(:,ind) =  ASD(aI_history(:,ind),dtb, 3, 2,'method','TD');
        end
        ElapsedTime.MTS_v_his = toc;
        dI_history = zeros(size(aI_history));
        tic;
        for ind = 1:nI
            dI_history(:,ind) =  ASD(aI_history(:,ind),dtb, 3, 1,'method','TD');
        end
        ElapsedTime.MTS_d_his = toc;
    case 'fft'
        vI_history = zeros(size(aI_history));
        tic;
        for ind = 1:nI
            vI_history(:,ind) =  ASD(aI_history(:,ind),dtb, 3, 2,'method','fft');
        end
        ElapsedTime.MTS_v_his = toc;
        dI_history = zeros(size(aI_history));
        tic;
        for ind = 1:nI
            dI_history(:,ind) =  ASD(aI_history(:,ind),dtb, 3, 1,'method','fft');
        end
        ElapsedTime.MTS_d_his = toc;
end
%% initial condition
da = da0; va = va0; aa = aa0;
if issparse(Ma); fa = sparse(na,1); else; fa = zeros(na,1); end
fa(Set_load_A) = Load_A(0);
[MatA, ParaA, ~, ElapsedTime.Time_ini_A] = ...
                feval(strcat(TI_typeA,'_ini'),ParaA,dta, ... % parameters / time step size
                Ma(Adof_A,Adof_A),Da(Adof_A,Adof_A),Ka(Adof_A,Adof_A), ...
                solve_opt);
db = db0; vb = vb0; ab = ab0;
if issparse(Mb); fb = sparse(nb,1); else; fb = zeros(nb,1); end
fb(Set_load_B) = Load_B(0);
[MatB, ParaB, ~, ElapsedTime.Time_ini_B] = ...
                feval(strcat(TI_typeB,'_ini'),ParaB,dtb, ... % parameters / time step size
                Mb(Bdof_B,Bdof_B),Db(Bdof_B,Bdof_B),Kb(Bdof_B,Bdof_B), ...
                solve_opt);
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


%% Time-stepping loop
ElapsedTime.A = 0; ElapsedTime.B = 0;
ElapsedTime.A_NN = 0; ElapsedTime.B_NN = 0;
ElapsedTime.SAV = 0;

fa_pre = fa; fb_pre = fb;
for step=1:num_t
    %% For subdomain B
    B_int_order = unique(nb*((1:ParaB.p-1)-1)+Bdof_B);
    if ParaB.g(end)~=1; error('check ParaB'); end
    for j=1:mAB
        fb_pre = fb;
        for ind = 1:ParaB.p
            time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
            if ind == ParaB.p
                db(Idof_B) = dI_history(1+(step-1)*mAB+j,:);                vb(Idof_B) = vI_history(1+(step-1)*mAB+j,:);                ab(Idof_B) = aI_history(1+(step-1)*mAB+j,:);
                tic;
                fintBI((nb-nI)*(ind-1)+1:(nb-nI)*ind,1) = Mb(Bdof_B,Idof_B)*ab(Idof_B) + Db(Bdof_B,Idof_B)*vb(Idof_B) + Kb(Bdof_B,Idof_B)*db(Idof_B);
                ElapsedTime.B_NN = ElapsedTime.B_NN + toc;
            else
                db_int(nb*(ind-1)+Idof_B) = (1-ParaB.g(ind))*dI_history(1+(step-1)*mAB+j-1,:) + ParaB.g(ind)*dI_history(1+(step-1)*mAB+j,:); % linear interpolation
                vb_int(nb*(ind-1)+Idof_B) = (1-ParaB.g(ind))*vI_history(1+(step-1)*mAB+j-1,:) + ParaB.g(ind)*vI_history(1+(step-1)*mAB+j,:); % linear interpolation
                ab_int(nb*(ind-1)+Idof_B) = (1-ParaB.g(ind))*aI_history(1+(step-1)*mAB+j-1,:) + ParaB.g(ind)*aI_history(1+(step-1)*mAB+j,:); % linear interpolation
                tic;
                fintBI((nb-nI)*(ind-1)+1:(nb-nI)*ind,1) = Mb(Bdof_B,Idof_B)*ab_int(nb*(ind-1)+Idof_B) + Db(Bdof_B,Idof_B)*vb_int(nb*(ind-1)+Idof_B) + Kb(Bdof_B,Idof_B)*db_int(nb*(ind-1)+Idof_B);
                ElapsedTime.B_NN = ElapsedTime.B_NN + toc;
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

    %% For subdomain A
    fa_pre = fa;
    A_int_order = unique(na*((1:ParaA.p-1)-1)+Adof_A);
    if ParaA.g(end)~=1; error('check ParaA'); end
    for ind = 1:ParaA.p
        time = (step-1+ParaA.g(ind))*dta;
        if ind == ParaA.p
            da(Idof_A) = dI_history(1+step*mAB,:);            va(Idof_A) = vI_history(1+step*mAB,:);            aa(Idof_A) = aI_history(1+step*mAB,:);
            tic;
            fintAI((na-nI)*(ind-1)+1:(na-nI)*ind,1) = Ma(Adof_A,Idof_A)*aa(Idof_A) + Da(Adof_A,Idof_A)*va(Idof_A) + Ka(Adof_A,Idof_A)*da(Idof_A);
            ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
        else
            da_int(na*(ind-1)+Idof_A) = interp1((step-1)*dta+(0:mAB)'*dtb,[db0(Idof_B), dbj(Idof_B,:)]',time)';
            va_int(na*(ind-1)+Idof_A) = interp1((step-1)*dta+(0:mAB)'*dtb,[vb0(Idof_B), vbj(Idof_B,:)]',time)';
            aa_int(na*(ind-1)+Idof_A) = interp1((step-1)*dta+(0:mAB)'*dtb,[ab0(Idof_B), abj(Idof_B,:)]',time)';
            tic;
            fintAI((na-nI)*(ind-1)+1:(na-nI)*ind,1) = Ma(Adof_A,Idof_A)*aa_int(na*(ind-1)+Idof_A) + Da(Adof_A,Idof_A)*va_int(na*(ind-1)+Idof_A) + Ka(Adof_A,Idof_A)*da_int(na*(ind-1)+Idof_A);
            ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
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


    %% SAV stabilization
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

    %% Save the data   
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
            end
        else
            for j=1:mAB*ParaB.p
                posind = (cnt-2)*mAB*ParaB.p + 1 + j;    
                db_history(posind,:) = dbj_all(((1:ParaB.p)-1)*nb+Nset_Save_db,j);
                vb_history(posind,:) = vbj_all(((1:ParaB.p)-1)*nb+Nset_Save_vb,j);
                ab_history(posind,:) = abj_all(((1:ParaB.p)-1)*nb+Nset_Save_ab,j);
            end
        end        
    end
end
ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B;
ElapsedTime.MTS_history = ElapsedTime.MTS_v_his + ElapsedTime.MTS_d_his;
ElapsedTime.MTS = ElapsedTime.A + ElapsedTime.B;
ElapsedTime.MTS_NN = ElapsedTime.MTS_NN + ElapsedTime.A_NN + ElapsedTime.B_NN;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS + ElapsedTime.MTS_NN + ElapsedTime.MTS_history;

