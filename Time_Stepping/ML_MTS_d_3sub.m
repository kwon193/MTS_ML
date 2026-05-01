function [time_dta,time_dtb,time_dtc,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,dc_history,vc_history,ac_history,lambda_history,ElapsedTime] = ...
            ML_MTS_d_3sub(TI_typeA, TI_typeB, TI_typeC, ParaA, ParaB, ParaC, I, SAV, ... % Types / Parameters
            mAB,mAC,dta,T, ... % time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,Mc,Dc,Kc,ca,cb,cc, ... % Matrix
            NNnet, ... % Neural Network for Lagrange mutilpliers
            fext,Set_load_A,Load_A,Set_load_B,Load_B,Set_load_C,Load_C, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,dc0,vc0,ac0,lambda0,fa0,fb0,fc0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_dc,Nset_Save_vc,Nset_Save_ac,Nset_Save_lambda,solve_opt, save_freq) % save data

%%%%%%%% Coupling any TI schemes for three subdomains
% ML -> displacement on the interface
% TI -> solutions in subdomains
% S.B. Kwon (10/23/25)
% solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 41+16; save_freq = 1; end

if ~isfield(ParaA,'show_sub_stage_opt'); ParaA.show_sub_stage_opt = 0; end % 1: show / 0: off
if ~isfield(ParaB,'show_sub_stage_opt'); ParaB.show_sub_stage_opt = 0; end
if ~isfield(ParaC,'show_sub_stage_opt'); ParaC.show_sub_stage_opt = 0; end

%% No computation of Lagrange multipliers
time_lambda = [];
lambda_history = [];

%% Size of matrix
na = size(Ma,1); nb = size(Mb,1); nc = size(Mc,1); nI = size(ca,1);
caT = ca'; cbT = cb'; ccT =cc';

[Adof_I,Idof_A] = find(ca); [Bdof_I,Idof_B] = find(cb); [Cdof_I,Idof_C] = find(cc); % Adof_I: dof on I correpsonding to A / Idof_A: dof in A correpsonding to I
Adof_A = (1:na)'; Adof_A(Idof_A) = []; Bdof_B = (1:nb)'; Bdof_B(Idof_B) = []; Cdof_C = (1:nc)'; Cdof_C(Idof_C) = [];
nafree = length(Adof_A); nbfree = length(Bdof_B); ncfree = length(Cdof_C);


%% Time step	
dtb = dta/mAB;
dtc = dta/mAC;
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

%% Initial matrix (Save data)
da_history = zeros(length(time_dta),length(Nset_Save_da));
va_history = zeros(length(time_dta),length(Nset_Save_va));
aa_history = zeros(length(time_dta),length(Nset_Save_aa));
db_history = zeros(length(time_dtb),length(Nset_Save_db));
vb_history = zeros(length(time_dtb),length(Nset_Save_vb));
ab_history = zeros(length(time_dtb),length(Nset_Save_ab));
dc_history = zeros(length(time_dtc),length(Nset_Save_dc));
vc_history = zeros(length(time_dtc),length(Nset_Save_vc));
ac_history = zeros(length(time_dtc),length(Nset_Save_ac));

cnt = 1;
da_history(cnt,:) = da0(Nset_Save_da);
va_history(cnt,:) = va0(Nset_Save_va);
aa_history(cnt,:) = aa0(Nset_Save_aa);
db_history(cnt,:) = db0(Nset_Save_db);
vb_history(cnt,:) = vb0(Nset_Save_vb);
ab_history(cnt,:) = ab0(Nset_Save_ab);
dc_history(cnt,:) = dc0(Nset_Save_dc);
vc_history(cnt,:) = vc0(Nset_Save_vc);
ac_history(cnt,:) = ac0(Nset_Save_ac);

%% ML part (acceleration)
x_data = fext((0:dtc:T)');
tic;
dI_history = minibatchpredict(NNnet.net, NNnet.x_scale.*x_data + NNnet.x_trans, SequencePaddingDirection="left", ...
                UniformOutput=false,ExecutionEnvironment='auto');
dI_history = (double(dI_history{1}) - NNnet.y_trans)./NNnet.y_scale;
ElapsedTime.MTS_NN = toc;

%% Find velocity, acceleration (Central difference)
switch 'BD'
    case 'BD' % backward difference with zero padding
        tic;
        vI_history = diff([zeros(1,nI); dI_history])/dtc;
        ElapsedTime.MTS_v_his = toc;
        tic;
        aI_history = diff([zeros(1,nI); vI_history])/dtc;
        ElapsedTime.MTS_a_his = toc;
    case 'CD'
        vI_history = zeros(size(dI_history));
        tic;
        vI_history(2:end-1,:) = (dI_history(3:end,:) - dI_history(1:end-2,:))/2/dtc;
        vI_history(1,:) = (dI_history(2,:) - dI_history(1,:))/dtc;
        vI_history(end,:) = (dI_history(end,:) - dI_history(end-1,:))/dtc;
        ElapsedTime.MTS_v_his = toc;
        aI_history = zeros(size(dI_history));
        tic;
        aI_history(2:end-1,:) = (vI_history(3:end,:) - vI_history(1:end-2,:))/2/dtc;
        aI_history(1,:) = (vI_history(2,:) - vI_history(1,:))/dtc;
        aI_history(end,:) = (vI_history(end,:) - vI_history(end-1,:))/dtc;
        ElapsedTime.MTS_a_his = toc;
    case 'TD'
        vI_history = zeros(size(dI_history));
        tic;
        for ind = 1:nI
            vI_history(:,ind) =  ASD(dI_history(:,ind),dtc, 1, 2,'method','TD');
        end
        ElapsedTime.MTS_v_his = toc;
        aI_history = zeros(size(dI_history));
        tic;
        for ind = 1:nI
            aI_history(:,ind) =  ASD(dI_history(:,ind),dtc, 1, 3,'method','TD');
        end
        ElapsedTime.MTS_a_his = toc;
    case 'fft'
        vI_history = zeros(size(dI_history));
        tic;
        for ind = 1:nI
            vI_history(:,ind) =  ASD(dI_history(:,ind),dtc, 1, 2,'method','fft');
        end
        ElapsedTime.MTS_v_his = toc;
        aI_history = zeros(size(dI_history));
        tic;
        for ind = 1:nI
            aI_history(:,ind) =  ASD(dI_history(:,ind),dtc, 1, 3,'method','fft');
        end
        ElapsedTime.MTS_a_his = toc;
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
dc = dc0; vc = vc0; ac = ac0;
if issparse(Mc); fc = sparse(nc,1); else; fc = zeros(nc,1); end
fc(Set_load_C) = Load_C(0);
[MatC, ParaC, ~, ElapsedTime.Time_ini_C] = ...
                feval(strcat(TI_typeC,'_ini'),ParaC,dtc, ... % parameters / time step size
                Mc(Cdof_C,Cdof_C),Dc(Cdof_C,Cdof_C),Kc(Cdof_C,Cdof_C), ...
                solve_opt);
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


%% Time-stepping loop
ElapsedTime.A = 0; ElapsedTime.B = 0; ElapsedTime.C = 0;
ElapsedTime.A_NN = 0; ElapsedTime.B_NN = 0; ElapsedTime.C_NN = 0;
ElapsedTime.SAV = 0;

fa_pre = fa; fb_pre = fb; fc_pre = fc;
for step=1:num_t
    %% For subdomain C
    C_int_order = unique(nc*((1:ParaC.p-1)-1)+Cdof_C);
    if ParaC.g(end)~=1; error('check ParaB'); end
    for j=1:mAC
        fc_pre = fc;
        for ind = 1:ParaC.p
            time = ((step-1)*mAC+j-1+ParaC.g(ind))*dtc;
            if ind == ParaB.p
                dc(Idof_C) = dI_history(1+(step-1)*mAC+j,Cdof_I);                vc(Idof_C) = vI_history(1+(step-1)*mAC+j,Cdof_I);                ac(Idof_C) = aI_history(1+(step-1)*mAC+j,Cdof_I);
                tic;
                fintCI(ncfree*(ind-1)+1:ncfree*ind,1) = Mc(Cdof_C,Idof_C)*ac(Idof_C) + Dc(Cdof_C,Idof_C)*vc(Idof_C) + Kc(Cdof_C,Idof_C)*dc(Idof_C);
                ElapsedTime.C_NN = ElapsedTime.C_NN + toc;
            else
                dc_int(nc*(ind-1)+Idof_C) = (1-ParaC.g(ind))*dI_history(1+(step-1)*mAC+j-1,Cdof_I) + ParaC.g(ind)*dI_history(1+(step-1)*mAC+j,Cdof_I); % linear interpolation
                vc_int(nc*(ind-1)+Idof_C) = (1-ParaC.g(ind))*vI_history(1+(step-1)*mAC+j-1,Cdof_I) + ParaC.g(ind)*vI_history(1+(step-1)*mAC+j,Cdof_I); % linear interpolation
                ac_int(nc*(ind-1)+Idof_C) = (1-ParaC.g(ind))*aI_history(1+(step-1)*mAC+j-1,Cdof_I) + ParaC.g(ind)*aI_history(1+(step-1)*mAC+j,Cdof_I); % linear interpolation
                tic;
                fintCI(ncfree*(ind-1)+1:ncfree*ind,1) = Mc(Cdof_C,Idof_C)*ac_int(nc*(ind-1)+Idof_C) + Dc(Cdof_C,Idof_C)*vc_int(nc*(ind-1)+Idof_C) + Kc(Cdof_C,Idof_C)*dc_int(nc*(ind-1)+Idof_C);
                ElapsedTime.C_NN = ElapsedTime.C_NN + toc;
            end                
        end

        if ~isempty(Cdof_C)  
            [dc(Cdof_C),vc(Cdof_C),ac(Cdof_C),fc(Cdof_C),Time_c_loop,dc_int(C_int_order,:),vc_int(C_int_order,:),ac_int(C_int_order,:)] = ...
                    feval(strcat(TI_typeC,'_loop'),ParaC,dtc, ... % parameters / time step size
                    MatC, ... % Matrix
                    Mc(Cdof_C,Cdof_C),Dc(Cdof_C,Cdof_C),Kc(Cdof_C,Cdof_C), ... % Matrix
                    ParaC.Set_load_CC,ParaC.Load_CC, ...% Force function
                    -fintCI,...%Force value
                    dc(Cdof_C),vc(Cdof_C),ac(Cdof_C),fc_pre(Cdof_C),(step-1)*mAC+j, ... % current state
                    solve_opt, TOL, MAXIT);    
            ElapsedTime.C = ElapsedTime.C + Time_c_loop;
        end    
        if j==1
            dcj = dc;        vcj = vc;        acj = ac;
            if ParaC.show_sub_stage_opt == 1
                dcj_all = [dc_int; dc];
                vcj_all = [vc_int; vc];
                acj_all = [ac_int; ac];
            end
        else
            dcj(:,j) = dc;        vcj(:,j) = vc;        acj(:,j) = ac;
            if ParaC.show_sub_stage_opt == 1
                dcj_all(:,j) = [dc_int; dc];
                vcj_all(:,j) = [vc_int; vc];
                acj_all(:,j) = [ac_int; ac];
            end
        end
    end

    %% For subdomain B
    B_int_order = unique(nb*((1:ParaB.p-1)-1)+Bdof_B);
    if ParaB.g(end)~=1; error('check ParaB'); end
    for j=1:mAB
        fb_pre = fb;
        for ind = 1:ParaB.p
            time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
            if ind == ParaB.p
                db(Idof_B) = interp1(time_dtc,dI_history,time,'linear','extrap')';
                vb(Idof_B) = interp1(time_dtc,vI_history,time,'linear','extrap')';
                ab(Idof_B) = interp1(time_dtc,aI_history,time,'linear','extrap')';
                tic;
                fintBI(nbfree*(ind-1)+1:nbfree*ind,1) = Mb(Bdof_B,Idof_B)*ab(Idof_B) + Db(Bdof_B,Idof_B)*vb(Idof_B) + Kb(Bdof_B,Idof_B)*db(Idof_B);
                ElapsedTime.B_NN = ElapsedTime.B_NN + toc;
            else
                db_int(nb*(ind-1)+Idof_B) = interp1(time_dtc,dI_history,time,'linear','extrap')';
                vb_int(nb*(ind-1)+Idof_B) = interp1(time_dtc,vI_history,time,'linear','extrap')';
                ab_int(nb*(ind-1)+Idof_B) = interp1(time_dtc,aI_history,time,'linear','extrap')';
                tic;
                fintBI(nbfree*(ind-1)+1:nbfree*ind,1) = Mb(Bdof_B,Idof_B)*ab_int(nb*(ind-1)+Idof_B) + Db(Bdof_B,Idof_B)*vb_int(nb*(ind-1)+Idof_B) + Kb(Bdof_B,Idof_B)*db_int(nb*(ind-1)+Idof_B);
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
            da(Idof_A) = dI_history(1+step*mAC,Adof_I);            va(Idof_A) = vI_history(1+step*mAC,Adof_I);            aa(Idof_A) = aI_history(1+step*mAC,Adof_I);
            tic;
            fintAI(nafree*(ind-1)+1:nafree*ind,1) = Ma(Adof_A,Idof_A)*aa(Idof_A) + Da(Adof_A,Idof_A)*va(Idof_A) + Ka(Adof_A,Idof_A)*da(Idof_A);
            ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
        else
            da_int(na*(ind-1)+Idof_A) = interp1(time_dtc,dI_history,time,'linear','extrap')';
            va_int(na*(ind-1)+Idof_A) = interp1(time_dtc,vI_history,time,'linear','extrap')';
            aa_int(na*(ind-1)+Idof_A) = interp1(time_dtc,aI_history,time,'linear','extrap')';
            tic;
            fintAI(nafree*(ind-1)+1:nafree*ind,1) = Ma(Adof_A,Idof_A)*aa_int(na*(ind-1)+Idof_A) + Da(Adof_A,Idof_A)*va_int(na*(ind-1)+Idof_A) + Ka(Adof_A,Idof_A)*da_int(na*(ind-1)+Idof_A);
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
        Gtotal = va'*(fa - Da*va) + vb'*(fb - Db*vb) + vc'*(fc - Dc*vc);
        Etotal = va'*Ma*va + da'*Ka*da + vb'*Mb*vb + db'*Kb*db + vc'*Mc*vc + dc'*Kc*dc;
        r = r / (1 - dta*Gtotal/(Etotal+SAV.c0));
        xi_old = xi; xi = r / (Etotal+SAV.c0);
        xijB = L0xiB*xi_old + LmxiB*xi;
        etaB = 1-(1-xijB).^upsilon;
        xijC = L0xiC*xi_old + LmxiC*xi;
        etaC = 1-(1-xijC).^upsilon;
        if ParaC.show_sub_stage_opt == 0
            acj = acj.*etaC; vcj = vcj.*etaC; dcj = dcj.*etaC;
        else
            acj_all = acj_all.*etaC; vcj_all = vcj_all.*etaC; dcj_all = dcj_all.*etaC;
        end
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
        if ParaC.show_sub_stage_opt == 0
            ac = acj(:,end); vc = vcj(:,end); dc = dcj(:,end);
        else
            ac = acj_all(:,end); vc = vcj_all(:,end); dc = dcj_all(:,end);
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
                dc_history(posind,:) = dcj_all(((1:ParaC.p)-1)*nc+Nset_Save_dc,j);
                vc_history(posind,:) = vcj_all(((1:ParaC.p)-1)*nc+Nset_Save_vc,j);
                ac_history(posind,:) = acj_all(((1:ParaC.p)-1)*nc+Nset_Save_ac,j);
            end
        end        

    end
end
ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B + ElapsedTime.Time_ini_C;
ElapsedTime.MTS = ElapsedTime.A + ElapsedTime.B + ElapsedTime.C;
ElapsedTime.MTS_NN = ElapsedTime.MTS_NN + ElapsedTime.A_NN + ElapsedTime.B_NN + ElapsedTime.C_NN;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS + ElapsedTime.MTS_NN;
