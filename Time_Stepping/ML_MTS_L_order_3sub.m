function [time_dta,time_dtb,time_dtc,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,dc_history,vc_history,ac_history,lambda_history,ElapsedTime] = ...
            ML_MTS_L_order_3sub(TI_typeA, TI_typeB, TI_typeC, ParaA, ParaB, ParaC, I, SAV, ... % Types / Parameters
            mAB,mAC,dta,T, ... % time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,Mc,Dc,Kc,ca,cb,cc, ... % Matrix
            NNnet, ... % Neural Network for Lagrange mutilpliers
            fext,Set_load_A,Load_A,Set_load_B,Load_B,Set_load_C,Load_C, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,dc0,vc0,ac0,lambda0,fa0,fb0,fc0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_dc,Nset_Save_vc,Nset_Save_ac,Nset_Save_lambda,solve_opt, save_freq) % save data

%%%%%%%% Coupling any TI schemes for three subdomains
% Last subdomain: smallest time-step and stiffest
% ML -> Lagrange multipliers on the interface 
% TI -> solutions in subdomains
% S.B. Kwon (10/23/25)
% solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 41+16; save_freq = 1; end

if ~isfield(ParaA,'show_sub_stage_opt'); ParaA.show_sub_stage_opt = 0; end % 1: show / 0: off
if ~isfield(ParaB,'show_sub_stage_opt'); ParaB.show_sub_stage_opt = 0; end
if ~isfield(ParaC,'show_sub_stage_opt'); ParaC.show_sub_stage_opt = 0; end

%% Size of matrix
na = size(Ma,1); nb = size(Mb,1); nc = size(Mc,1); nI = size(ca,1);
caT = ca'; cbT = cb'; ccT = cc';

Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';  Mcnode = full(sum(Mc))';
MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode; MIcnode = abs(cc)*Mcnode;
MInode = (MIanode.*MIbnode.*MIcnode)./(MIanode+MIbnode+MIcnode);



%% Time step	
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
time_lambda = (0:dtc:T)';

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
lambda_history = zeros(length(time_lambda),length(Nset_Save_lambda));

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
lambda_history(cnt,:) = lambda0(Nset_Save_lambda);

%% ML part (Lagrange multipliers)
x_data = fext(time_lambda);
tic;
xI_history = minibatchpredict(NNnet.net, NNnet.x_scale.*x_data + NNnet.x_trans, SequencePaddingDirection="left", ...
                UniformOutput=false,ExecutionEnvironment='auto');
lambda_history = (double(xI_history{1}) - NNnet.y_trans)./NNnet.y_scale;
ElapsedTime.MTS_NN = toc;

%% Order for computing subdomain solutions (C: always first)
Pre_sub = NNnet.Pre_sub;
if isscalar(find(Pre_sub(:,end)==1))
    if find(Pre_sub(:,end)==1)==1 % C -> A -> B
        Order = [3,1,2];
    elseif find(Pre_sub(:,end)==1)==2 % C -> B -> A
        Order = [3,2,1];
    end
else % C -> B -> A (b/c dta > dtb)
    Order = [3,2,1];
end
[Adof_I,Idof_A] = find(ca); [Bdof_I,Idof_B] = find(cb); [Cdof_I,Idof_C] = find(cc); % Adof_I: dof on I correpsonding to A / Idof_A: dof in A correpsonding to I
[ABdof_I,A_ABdof_I,B_ABdof_I] = intersect(Adof_I,Bdof_I); [BCdof_I,B_BCdof_I,C_BCdof_I] = intersect(Bdof_I,Cdof_I); [ACdof_I,A_ACdof_I,C_ACdof_I] = intersect(Adof_I,Cdof_I);

Idof_A_AB = Idof_A(A_ABdof_I); Idof_A_AC = Idof_A(A_ACdof_I); Idof_B_AB = Idof_B(B_ABdof_I); Idof_B_BC = Idof_B(B_BCdof_I); Idof_C_AC = Idof_C(C_ACdof_I); Idof_C_BC = Idof_C(C_BCdof_I);

Adof_AB = (1:na)'; Adof_AB(Idof_A_AB) = []; Adof_AC = (1:na)'; Adof_AC(Idof_A_AC) = []; % free part
Bdof_AB = (1:nb)'; Bdof_AB(Idof_B_AB) = []; Bdof_BC = (1:nb)'; Bdof_BC(Idof_B_BC) = [];
Cdof_BC = (1:nc)'; Cdof_BC(Idof_C_BC) = []; Cdof_AC = (1:nc)'; Cdof_AC(Idof_C_AC) = [];

%% initial condition
if Order(2) == 1 % C -> A -> B
    Adof_A = (1:na)'; Adof_A(unique([Idof_A_AC])) = []; 
    Bdof_B = (1:nb)'; Bdof_B(unique([Idof_B_BC; Idof_B_AB])) = [];
elseif Order(2) == 2 % C -> B -> A
    Adof_A = (1:na)'; Adof_A(unique([Idof_A_AB;Idof_A_AC])) = []; 
    Bdof_B = (1:nb)'; Bdof_B(unique([Idof_B_BC])) = []; 
end
nafree = length(Adof_A); nbfree = length(Bdof_B);
% Subdomain A
da = da0; va = va0; aa = aa0;
if issparse(Ma); fa = sparse(na,1); else; fa = zeros(na,1); end
fa(Set_load_A) = Load_A(0);
[MatA, ParaA, ~, ElapsedTime.Time_ini_A] = ...
                feval(strcat(TI_typeA,'_ini'),ParaA,dta, ... % parameters / time step size
                Ma(Adof_A,Adof_A),Da(Adof_A,Adof_A),Ka(Adof_A,Adof_A), ...
                solve_opt);
% Subdomain B
db = db0; vb = vb0; ab = ab0;
if issparse(Mb); fb = sparse(nb,1); else; fb = zeros(nb,1); end
fb(Set_load_B) = Load_B(0);
[MatB, ParaB, ~, ElapsedTime.Time_ini_B] = ...
                feval(strcat(TI_typeB,'_ini'),ParaB,dtb, ... % parameters / time step size
                Mb(Bdof_B,Bdof_B),Db(Bdof_B,Bdof_B),Kb(Bdof_B,Bdof_B), ...
                solve_opt);
% Subdomain C
dc = dc0; vc = vc0; ac = ac0;
if issparse(Mc); fc = sparse(nc,1); else; fc = zeros(nc,1); end
fc(Set_load_C) = Load_C(0);
[MatC, ParaC, ~, ElapsedTime.Time_ini_C] = ...
                feval(strcat(TI_typeC,'_ini'),ParaC,dtc, ... % parameters / time step size
                Mc,Dc,Kc, ...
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
    fintC = zeros(ParaC.p*nc,mAC);
    for j=1:mAC
        fc_pre = fc;        
        for ind = 1:ParaC.p
            time = ((step-1)*mAC+j-1+ParaC.g(ind))*dtc;
            lambdaC = interp1(time_dtc,lambda_history,time,'linear','extrap');
            % lambdaC = lambda_history(((step-1)*mAC+j-1)*ParaC.p+ind+1,:);
            tic;
            fintC(nc*(ind-1)+1:nc*ind,j) = ccT*lambdaC';
            ElapsedTime.C_NN = ElapsedTime.C_NN + toc;
        end

        [dc,vc,ac,fc,Time_c_loop,dc_int,vc_int,ac_int] = ...
                feval(strcat(TI_typeC,'_loop'),ParaC,dtc, ... % parameters / time step size
                MatC, ... % Matrix
                Mc,Dc,Kc, ... % Matrix
                Set_load_C,Load_C, ...% Force function
                -fintC(:,j),...%Force value
                dc,vc,ac,fc_pre,(step-1)*mAC+j, ... % current state
                solve_opt, TOL, MAXIT);
        ElapsedTime.C = ElapsedTime.C + Time_c_loop;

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

    if Order(2) == 1 % C -> A -> B
        %% For subdomain A
        fa_pre = fa;
        A_int_order = unique(na*((1:ParaA.p-1)-1)+Adof_A);
        if ParaA.g(end)~=1; error('check ParaA'); end
        for ind = 1:ParaA.p
            time = (step-1+ParaA.g(ind))*dta;
            lambdaA = interp1(time_dtc,lambda_history,time,'linear','extrap');
            tic;
            fintA(na*(ind-1)+1:na*ind,1) = caT*lambdaA';
            ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
            if ind == ParaA.p
                da(Idof_A_AC) = dcj(Idof_C_AC,end);        va(Idof_A_AC) = vcj(Idof_C_AC,end);        aa(Idof_A_AC) = acj(Idof_C_AC,end);
                fintAI(nafree*(ind-1)+1:nafree*ind,1) = Ma(Adof_A,Idof_A_AC)*aa(Idof_A_AC) + Da(Adof_A,Idof_A_AC)*va(Idof_A_AC) + Ka(Adof_A,Idof_A_AC)*da(Idof_A_AC) + fintA(Adof_A);
            else
                da_int(na*(ind-1)+Idof_A_AC) = interp1((step-1)*dta+(0:mAC)'*dtc,[dc0(Idof_C_AC), dcj(Idof_C_AC,:)]',time)';
                va_int(na*(ind-1)+Idof_A_AC) = interp1((step-1)*dta+(0:mAC)'*dtc,[vc0(Idof_C_AC), vcj(Idof_C_AC,:)]',time)';
                aa_int(na*(ind-1)+Idof_A_AC) = interp1((step-1)*dta+(0:mAC)'*dtc,[ac0(Idof_C_AC), acj(Idof_C_AC,:)]',time)';
                fintAI(nafree*(ind-1)+1:nafree*ind,1) = Ma(Adof_A,Idof_A_AC)*aa_int(na*(ind-1)+Idof_A_AC) + Da(Adof_A,Idof_A_AC)*va_int(na*(ind-1)+Idof_A_AC) + Ka(Adof_A,Idof_A_AC)*da_int(na*(ind-1)+Idof_A_AC) + fintA(Adof_A);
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
        
        %% For subdomain B
        B_int_order = unique(nb*((1:ParaB.p-1)-1)+Bdof_B);
        if ParaB.g(end)~=1; error('check ParaB'); end
        for j=1:mAB
            fb_pre = fb;
            for ind = 1:ParaB.p
                time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
                lambdaB = interp1(time_dtc,lambda_history,time,'linear','extrap');
                tic;
                fintB(nb*(ind-1)+1:nb*ind,1) = cbT*lambdaB';
                ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
                if ind == ParaB.p
                    if j == mAB
                        db(Idof_B_AB) = da(Idof_A_AB);                    vb(Idof_B_AB) = va(Idof_A_AB);                    ab(Idof_B_AB) = aa(Idof_A_AB);
                        db(Idof_B_BC) = dcj(Idof_C_BC,end);               vb(Idof_B_BC) = vcj(Idof_C_BC,end);               ab(Idof_B_BC) = acj(Idof_C_BC,end);
                    else
                        db(Idof_B_AB) = interp1((step-1+(0:1))'*dta,[da0(Idof_A_AB), da(Idof_A_AB)]',time)';
                        vb(Idof_B_AB) = interp1((step-1+(0:1))'*dta,[va0(Idof_A_AB), va(Idof_A_AB)]',time)';
                        ab(Idof_B_AB) = interp1((step-1+(0:1))'*dta,[aa0(Idof_A_AB), aa(Idof_A_AB)]',time)';
                        db(Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[dc0(Idof_C_BC), dcj(Idof_C_BC,:)]',time)';
                        vb(Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[vc0(Idof_C_BC), vcj(Idof_C_BC,:)]',time)';
                        ab(Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[ac0(Idof_C_BC), acj(Idof_C_BC,:)]',time)';
                    end
                    fintBI(nbfree*(ind-1)+1:nbfree*ind,1) = Mb(Bdof_B,Idof_B)*ab(Idof_B) + Db(Bdof_B,Idof_B)*vb(Idof_B) + Kb(Bdof_B,Idof_B)*db(Idof_B) + fintB(Bdof_B);
                else
                    db_int(nb*(ind-1)+Idof_B_AB) = interp1((step-1+(0:1))'*dta,[da0(Idof_A_AB), da(Idof_A_AB)]',time)';
                    vb_int(nb*(ind-1)+Idof_B_AB) = interp1((step-1+(0:1))'*dta,[va0(Idof_A_AB), va(Idof_A_AB)]',time)';
                    ab_int(nb*(ind-1)+Idof_B_AB) = interp1((step-1+(0:1))'*dta,[aa0(Idof_A_AB), aa(Idof_A_AB)]',time)';
                    db_int(nb*(ind-1)+Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[dc0(Idof_C_BC), dcj(Idof_C_BC,:)]',time)';
                    vb_int(nb*(ind-1)+Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[vc0(Idof_C_BC), vcj(Idof_C_BC,:)]',time)';
                    ab_int(nb*(ind-1)+Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[ac0(Idof_C_BC), acj(Idof_C_BC,:)]',time)';
                    fintBI(nbfree*(ind-1)+1:nbfree*ind,1) = Mb(Bdof_B,Idof_B)*ab_int(nb*(ind-1)+Idof_B) + Db(Bdof_B,Idof_B)*vb_int(nb*(ind-1)+Idof_B) + Kb(Bdof_B,Idof_B)*db_int(nb*(ind-1)+Idof_B) + fintB(Bdof_B);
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
    elseif Order(2) == 2 % C -> B -> A
        %% For subdomain B
        B_int_order = unique(nb*((1:ParaB.p-1)-1)+Bdof_B);
        if ParaB.g(end)~=1; error('check ParaB'); end
        for j=1:mAB
            fb_pre = fb;
            for ind = 1:ParaB.p
                time = ((step-1)*mAB+j-1+ParaB.g(ind))*dtb;
                lambdaB = interp1(time_dtc,lambda_history,time,'linear','extrap');
                tic;
                fintB(nb*(ind-1)+1:nb*ind,1) = cbT*lambdaB';
                ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
                if ind == ParaB.p
                    if j == mAB
                        db(Idof_B_BC) = dcj(Idof_C_BC,end);               vb(Idof_B_BC) = vcj(Idof_C_BC,end);               ab(Idof_B_BC) = acj(Idof_C_BC,end);
                    else
                        db(Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[dc0(Idof_C_BC), dcj(Idof_C_BC,:)]',time)';
                        vb(Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[vc0(Idof_C_BC), vcj(Idof_C_BC,:)]',time)';
                        ab(Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[ac0(Idof_C_BC), acj(Idof_C_BC,:)]',time)';
                    end
                    fintBI(nbfree*(ind-1)+1:nbfree*ind,1) = Mb(Bdof_B,Idof_B_BC)*ab(Idof_B_BC) + Db(Bdof_B,Idof_B_BC)*vb(Idof_B_BC) + Kb(Bdof_B,Idof_B_BC)*db(Idof_B_BC) + fintB(Bdof_B);
                else
                    db_int(nb*(ind-1)+Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[dc0(Idof_C_BC), dcj(Idof_C_BC,:)]',time)';
                    vb_int(nb*(ind-1)+Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[vc0(Idof_C_BC), vcj(Idof_C_BC,:)]',time)';
                    ab_int(nb*(ind-1)+Idof_B_BC) = interp1((step-1)*dta+(0:mAC)'*dtc,[ac0(Idof_C_BC), acj(Idof_C_BC,:)]',time)';
                    fintBI(nbfree*(ind-1)+1:nbfree*ind,1) = Mb(Bdof_B,Idof_B_BC)*ab_int(nb*(ind-1)+Idof_B_BC) + Db(Bdof_B,Idof_B_BC)*vb_int(nb*(ind-1)+Idof_B_BC) + Kb(Bdof_B,Idof_B_BC)*db_int(nb*(ind-1)+Idof_B_BC) + fintB(Bdof_B);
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
            lambdaA = interp1(time_dtc,lambda_history,time,'linear','extrap');
            tic;
            fintA(na*(ind-1)+1:na*ind,1) = caT*lambdaA';
            ElapsedTime.A_NN = ElapsedTime.A_NN + toc;
            if ind == ParaA.p
                da(Idof_A_AC) = dcj(Idof_C_AC,end);        va(Idof_A_AC) = vcj(Idof_C_AC,end);        aa(Idof_A_AC) = acj(Idof_C_AC,end);
                da(Idof_A_AB) = dbj(Idof_B_AB,end);        va(Idof_A_AB) = vbj(Idof_B_AB,end);        aa(Idof_A_AB) = abj(Idof_B_AB,end);
                fintAI(nafree*(ind-1)+1:nafree*ind,1) = Ma(Adof_A,Idof_A)*aa(Idof_A) + Da(Adof_A,Idof_A)*va(Idof_A) + Ka(Adof_A,Idof_A)*da(Idof_A) + fintA(Adof_A);
            else
                da_int(na*(ind-1)+Idof_A_AC) = interp1((step-1)*dta+(0:mAC)'*dtc,[dc0(Idof_C_AC), dcj(Idof_C_AC,:)]',time)';
                va_int(na*(ind-1)+Idof_A_AC) = interp1((step-1)*dta+(0:mAC)'*dtc,[vc0(Idof_C_AC), vcj(Idof_C_AC,:)]',time)';
                aa_int(na*(ind-1)+Idof_A_AC) = interp1((step-1)*dta+(0:mAC)'*dtc,[ac0(Idof_C_AC), acj(Idof_C_AC,:)]',time)';
                da_int(na*(ind-1)+Idof_A_AB) = interp1((step-1)*dta+(0:mAB)'*dtb,[db0(Idof_B_AB), dbj(Idof_B_AB,:)]',time)';
                va_int(na*(ind-1)+Idof_A_AB) = interp1((step-1)*dta+(0:mAB)'*dtb,[vb0(Idof_B_AB), vbj(Idof_B_AB,:)]',time)';
                aa_int(na*(ind-1)+Idof_A_AB) = interp1((step-1)*dta+(0:mAB)'*dtb,[ab0(Idof_B_AB), abj(Idof_B_AB,:)]',time)';
                fintAI(nafree*(ind-1)+1:nafree*ind,1) = Ma(Adof_A,Idof_A)*aa_int(na*(ind-1)+Idof_A) + Da(Adof_A,Idof_A)*va_int(na*(ind-1)+Idof_A) + Ka(Adof_A,Idof_A)*da_int(na*(ind-1)+Idof_A) + fintA(Adof_A);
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
