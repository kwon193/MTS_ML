function [time_dta,time_dtb,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,Time_MTS,Time_MTS_ini,Time_MTS_1step,Time_MTS_2step,Time_MTS_3step,Time_MTS_4step] = ...
            MK_MTS(alphaA,alphaB,mAB,dta,T, ... % Newmark parameters / time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
            Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt) % save data
%%%%%%%% Krenk schemes
% MK method
% S.B. Kwon (11/12/24)
% solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

caT = ca'; cbT = cb';

% Size of matrix
na = size(Ma,1); nb = size(Mb,1); nI = size(ca,1);
% Time step	
dtb = dta/mAB;
num_t=round(T/dta);
time_dta = [0:dta:dta*num_t]';
time_dtb = [0:dtb:dtb*mAB*num_t]';

% Initial matrix (Save data)
da_history = zeros(num_t+1,length(Nset_Save_da));
va_history = zeros(num_t+1,length(Nset_Save_va));
aa_history = zeros(num_t+1,length(Nset_Save_aa));
db_history = zeros(num_t*mAB+1,length(Nset_Save_db));
vb_history = zeros(num_t*mAB+1,length(Nset_Save_vb));
ab_history = zeros(num_t*mAB+1,length(Nset_Save_ab));
lambda_history = zeros(num_t+1,length(Nset_Save_lambda));

% initial condition
da=da0; va=va0; aa=aa0;
db=db0; vb=vb0; ab=ab0;
fa=fa0; fb=fb0;
lambda = lambda0;

da_history(1,:) = da0(Nset_Save_da);
va_history(1,:) = va0(Nset_Save_va);
aa_history(1,:) = aa0(Nset_Save_aa);
db_history(1,:) = db0(Nset_Save_db);
vb_history(1,:) = vb0(Nset_Save_vb);
ab_history(1,:) = ab0(Nset_Save_ab);
lambda_history(1,:) = lambda0(Nset_Save_lambda);

tic
% Krenk parameters            
kappaA = 1 + alphaA; kappaB = 1 + alphaB;
a0a = kappaA; a1a = 2/dta; a2a = a1a^2/a0a; a3a = 2*a1a/a0a; a4a = a1a/a0a; a5a = -2/a0a;
a0b = kappaB; a1b = 2/dtb; a2b = a1b^2/a0b; a3b = 2*a1b/a0b; a4b = a1b/a0b; a5b = -2/a0b;

Ka1 = a0a*Ka + a1a*Da + a2a*Ma;
Kb1 = a0b*Kb + a1b*Db + a2b*Mb;

diagKa1 = 0; diagKb1 = 0;
if isdiag(Ka1)
    diagKa1 = 1; invKa1 = 1./diag(Ka1);
else
    if solve_opt==0 % LU
        [LKa1,UKa1]=lu(Ka1);
    elseif solve_opt==3 % inverse
        invKa1 = inv(Ka1);
    end
end
if isdiag(Kb1)
    diagKb1 = 1; invKb1 = 1./diag(Kb1);
else
    if solve_opt==0 % LU
        [LKb1,UKb1]=lu(Kb1);
    elseif solve_opt==3 % inverse
        invKb1 = inv(Kb1);
    end

end
Time_MTS_ini = toc;

tic
% Construct Hmat matrix
Ga = -caT;
if diagKa1 == 1 % Ka1 is diagonal matrix 
    Yda = invKa1.*Ga;
else
    if solve_opt==0
        Yda = UKa1\(LKa1\Ga);
    elseif solve_opt==1
        Yda = Ka1\Ga;
    elseif solve_opt==3
        Yda = invKa1*Ga;
    else
        Yda = zeros(na,nI);
        for ind = 1:nI
            [Yda(:,ind),~]=pcg(Ka1,Ga(:,ind),TOL,MAXIT);
        end        
    end
end

Ydb = zeros(nb,nI); Yvb = zeros(nb,nI);
for j = 1:mAB
    Gb = (-cbT - 2*Kb*Ydb + a3b*Mb*Yvb);
    if diagKb1 == 1 % Kb1 is diagonal matrix 
        dYdb = invKb1.*Gb;
    else
        if solve_opt==0
            dYdb = UKb1\(LKb1\Gb);
        elseif solve_opt==1
            dYdb = Kb1\Gb;
        elseif solve_opt==3
            dYdb = invKb1*Gb;
        else
            dYdb = zeros(nb,nI);
            for ind = 1:nI
                [dYdb(:,ind),~]=pcg(Kb1,Gb(ind,:)',TOL,MAXIT);
            end
        end
    end
    dYvb = a4b*dYdb + a5b*Yvb;
    Ydb = Ydb + dYdb;
    Yvb = Yvb + dYvb;
end
Hmat = ca*Yda + cb*Ydb;

if solve_opt==0 % LU
    [LHmat,UHmat]=lu(Hmat);
elseif solve_opt==3
    invHmat = inv(Hmat);
end

Time_MTS_2step = toc;

Time_MTS_1step = 0;
Time_MTS_3step = 0; Time_MTS_4step = 0;

for step=1:num_t
    %%% 1st step: M zbar = F
    % For subdomain A
    Ra = fa;
    fa(Set_load_A)= Load_A((step)*dta);
    tic
    Ra = Ra + fa - 2*Ka*da + a3a*Ma*va;
    if diagKa1 == 1 % Ma1 is diagonal matrix 
        ddabar = invKa1.*Ra;
    else
        if solve_opt==0
            ddabar = UKa1\(LKa1\Ra);
        elseif solve_opt==1
            ddabar = Ka1\Ra;
        elseif solve_opt==3
            ddabar = invKa1*Ra;
        else
            [ddabar,~]=pcg(Ka1,Ra,TOL,MAXIT);
        end
    end
    dvabar = a4a*ddabar + a5a*va;
    dabar = da + ddabar;
    vabar = va + dvabar;
    Time_MTS_1step = Time_MTS_1step + toc; 
    
    % For subdomain B 
    vbj=zeros(nb,mAB); dbj=zeros(nb,mAB);
    vbbar = vb; dbbar = db;
    ddbbarsum = zeros(nb,1);
    for j=1:mAB
        Rb = fb;
        fb(Set_load_B) = Load_B((step-1)*dta+j*dtb);
        tic
        Rb = Rb + fb - 2*Kb*dbbar + a3b*Mb*vbbar;
        if diagKb1 == 1 % Mb1 is diagonal matrix
            ddbbar = invKb1.*Rb;
        else
            if solve_opt==0
                ddbbar = UKb1\(LKb1\Rb);
            elseif solve_opt==1
                ddbbar = Kb1\Rb;
            elseif solve_opt==3
                ddbbar = invKb1*Rb;
            else
                [ddbbar,~]=pcg(Kb1,Rb,TOL,MAXIT);
            end
        end
        dvbbar = a4b*ddbbar + a5b*vbbar;
        dbbar = dbbar + ddbbar;
        vbbar = vbbar + dvbbar;
        ddbbarsum = ddbbarsum + ddbbar;
        Time_MTS_1step = Time_MTS_1step + toc; 

        dbj(:,j) = dbbar; vbj(:,j) = vbbar;
    end

    tic;
    Hrhs = ca*(ddabar/2 + da) + cb*(ddbbarsum/2 + db);
    if solve_opt==0
        lambda = UHmat\(LHmat\Hrhs);
    elseif solve_opt==1
        lambda = Hmat\Hrhs;
    elseif solve_opt==3
        lambda = invHmat*Hrhs;
    else
        [lambda,~]=pcg(Hmat,Hrhs,TOL,MAXIT);
    end
    Time_MTS_3step = Time_MTS_3step + toc; 

    % Update subdomain A
    tic
    Ra = -2*caT*lambda;
    if diagKa1 == 1 % Ma1 is diagonal matrix 
        dap = invKa1.*Ra;
    else
        if solve_opt==0
            dap = UKa1\(LKa1\Ra);
        elseif solve_opt==1
            dap = Ka1\Ra;
        elseif solve_opt==3
            dap = invKa1*Ra;
        else
            [dap,~]=pcg(Ka1,Ra,TOL,MAXIT);
        end
    end
    vap = a4a*dap;
    da = dabar + dap;
    va = vabar + vap;
    Time_MTS_4step = Time_MTS_4step + toc; 
    
    % For subdomain B 
    vbp = zeros(nb,1); dbp = zeros(nb,1);
    for j=1:mAB
        tic
        Rb = -2*cbT*lambda - 2*Kb*dbp + a3b*Mb*vbp;
        if diagKb1 == 1 % Mb1 is diagonal matrix
            ddbp = invKb1.*Rb;
        else
            if solve_opt==0
                ddbp = UKb1\(LKb1\Rb);
            elseif solve_opt==1
                ddbp = Kb1\Rb;
            elseif solve_opt==3
                ddbp = invKb1*Rb;
            else
                [ddbp,~]=pcg(Kb1,Rb,TOL,MAXIT);
            end
        end
        dvbp = a4b*ddbp + a5b*vbp;
        dbp = dbp + ddbp;
        vbp = vbp + dvbp;
        
        dbj(:,j) = dbj(:,j) + dbp; vbj(:,j) = vbj(:,j) + vbp;        
        Time_MTS_4step = Time_MTS_4step + toc; 
        db = dbj(:,end); vb = vbj(:,end);
    end

    % Save the data   
    da_history(step+1,:) = da(Nset_Save_da);
    va_history(step+1,:) = va(Nset_Save_va);
    % aa_history(step+1,:) = aa(Nset_Save_aa);
    for j=1:mAB
        db_history(1+mAB*(step-1)+j,:) = dbj(Nset_Save_db,j);
        vb_history(1+mAB*(step-1)+j,:) = vbj(Nset_Save_vb,j);
        % ab_history(1+mAB*(step-1)+j,:) = abj(Nset_Save_ab,j);
    end
    % lambda_history(step+1,:) = lambda(Nset_Save_lambda);
    tic
end
Time_MTS = Time_MTS_1step + Time_MTS_2step + Time_MTS_3step + Time_MTS_4step;