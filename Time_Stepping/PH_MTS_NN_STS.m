function [time_dta,time_dtb,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,ElapsedTime] = ...
            PH_MTS_NN_STS(deltaA,deltaB,alphaA,alphaB,mAB,dta,T, ... % Newmark parameters / time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
            NNnet, ... % Neural Network for Lagrange mutilpliers
            Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt) % save data
%%%%%%%% Newmark schemes
% PH method
% S.B. Kwon (05/11/21)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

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
time_dta = [0:dta:dta*num_t]';
time_dtb = [0:dtb:dtb*mAB*num_t]';
time_lambda = time_dtb;

% Initial matrix (Save data)
da_history = zeros(num_t+1,length(Nset_Save_da));
va_history = zeros(num_t+1,length(Nset_Save_va));
aa_history = zeros(num_t+1,length(Nset_Save_aa));
db_history = zeros(mAB*num_t+1,length(Nset_Save_db));
vb_history = zeros(mAB*num_t+1,length(Nset_Save_vb));
ab_history = zeros(mAB*num_t+1,length(Nset_Save_ab));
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
% Newmark parameters
a0a = deltaA*dta; a1a = alphaA*dta^2;
a2a = (1-deltaA)*dta; a3a = dta; a4a = (0.5-alphaA)*dta^2;
a0b = deltaB*dtb; a1b = alphaB*dtb^2;
a2b = (1-deltaB)*dtb; a3b = dtb; a4b = (0.5-alphaB)*dtb^2;

Ma1 = Ma + a0a*Da + a1a*Ka;
Mb1 = Mb + a0b*Db + a1b*Kb;

diagMa1 = 0; diagMb1 = 0;
if isdiag(Ma1)
    diagMa1 = 1; invMa1 = 1./diag(Ma1);
else
    if solve_opt==0 % LU
        [LMa1,UMa1]=lu(Ma1);
    elseif solve_opt==0.5 % LUP
        [LMa1,UMa1,PMa1]=lu(Ma1);
    elseif solve_opt==3 % inverse
        invMa1 = inv(Ma1);
    end
end
if isdiag(Mb1)
    diagMb1 = 1; invMb1 = 1./diag(Mb1); 
else
    if solve_opt==0 % LU
        [LMb1,UMb1]=lu(Mb1);
    elseif solve_opt==0.5 % LUP
        [LMb1,UMb1,PMb1]=lu(Mb1);
    elseif solve_opt==3 % inverse
        invMb1 = inv(Mb1);
    end
end

ElapsedTime.Time_STS_ini = toc;

tic

%%% 2nd step: MY = C'
% For subdomain A
Y1a=caT;
if diagMa1 == 1 % Ma1 is diagonal matrix 
    Yaa = invMa1.*Y1a;
else
    if solve_opt==0
        Yaa=UMa1\(LMa1\Y1a);
    elseif solve_opt==0.5
        Yaa=UMa1\(LMa1\(PMa1*Y1a));
    elseif solve_opt==1
        Yaa=Ma1\Y1a;
    elseif solve_opt==3
        Yaa=invMa1*Y1a;
    else
        Yaa = zeros(na,nI);
        for ind = 1:nI
            [Yaa(:,ind),~]=pcg(Ma1,Y1a(:,ind),TOL,MAXIT);
        end
    end
end
Yva = a0a*Yaa;
Yda = a1a*Yaa;

% For subdomain B (Y^B1=0)
Y1b=cbT;
if diagMb1 == 1 % Mb1 is diagonal matrix 
    Yab = invMb1.*Y1b;
else
    if solve_opt==0
        Yab=UMb1\(LMb1\Y1b);
    elseif solve_opt==0.5
        Yab=UMb1\(LMb1\(PMb1*Y1b));
    elseif solve_opt==1
        Yab=Mb1\Y1b;
    elseif solve_opt==3
        Yab=invMb1*Y1b;
    else
        Yab = zeros(nb,nI);
        for ind = 1:nI
            [Yab(:,ind),~]=pcg(Mb1,Y1b(:,ind),TOL,MAXIT);
        end
    end
end
Yvb = a0b*Yab;
Ydb = a1b*Yab;

% Construct Hmat matrix
Hmat = cb*Yvb+ca*Yva;
if solve_opt==0 % LU
    [LHmat,UHmat]=lu(Hmat);
elseif solve_opt==0.5 % LUP
    [LHmat,UHmat,PHmat]=lu(Hmat);
elseif solve_opt==3
    invHmat = inv(Hmat);
end

ElapsedTime.Time_STS_2step = toc;

ElapsedTime.Time_STS_1step = 0;
ElapsedTime.Time_STS_3step = 0;
ElapsedTime.Time_NN = 0;
for step=1:num_t
    lambda0 = lambda;
    %%%%% STS
    tic
    %%% 1st step: M zbar = F
    % For subdomain A
    fa(Set_load_A)= Load_A((step)*dta);
    b1a=(fa - Da*(va + a2a*aa) - Ka*(da+a3a*va+a4a*aa));
    if diagMa1 == 1 % Ma1 is diagonal matrix 
        aabar = invMa1.*b1a;
    else
        if solve_opt==0
            aabar=UMa1\(LMa1\b1a);
        elseif solve_opt==0.5
            aabar=UMa1\(LMa1\(PMa1*b1a));
        elseif solve_opt==1
            aabar=Ma1\b1a;
        elseif solve_opt==3
            aabar=invMa1*b1a;
        else
            [aabar,~]=pcg(Ma1,b1a,TOL,MAXIT);
        end 
    end
    vabar = va + a2a*aa + a0a*aabar;
    dabar = da + a3a*va + a4a*aa + a1a*aabar;     
    % For subdomain B 
    fb(Set_load_B)= Load_B((step)*dta);
    b1b=(fb - Db*(vb + a2b*ab) - Kb*(db+a3b*vb+a4b*ab));
    if diagMb1 == 1 % Mb1 is diagonal matrix 
        abbar = invMb1.*b1b;
    else
        if solve_opt==0
            abbar=UMb1\(LMb1\b1b);
        elseif solve_opt==0.5
            abbar=UMb1\(LMb1\(PMb1*b1a));
        elseif solve_opt==1
            abbar=Mb1\b1b;
        elseif solve_opt==3
            abbar=invMb1*b1b;
        else
            [abbar,~]=pcg(Mb1,b1b,TOL,MAXIT);
        end 
    end
    vbbar = vb + a2b*ab + a0b*abbar;
    dbbar = db + a3b*vb + a4b*ab + a1b*abbar;
    ElapsedTime.Time_STS_1step = ElapsedTime.Time_STS_1step + toc;
    %%% 3rd step: BY labmda = -FI + B zbar         
    tic
    Hrhs = cb*vbbar+ca*vabar;    
    if solve_opt==0
        lambda = UHmat\(LHmat\Hrhs);
    elseif solve_opt==0.5
        lambda = UHmat\(LHmat\(PHmat*Hrhs));
    elseif solve_opt==1
        lambda = Hmat\Hrhs;
    elseif solve_opt==3
        lambda = invHmat*Hrhs;
    else
        [lambda,~]=pcg(Hmat,Hrhs,TOL,MAXIT);
    end
    ElapsedTime.Time_STS_3step = ElapsedTime.Time_STS_3step + toc;
    
    % Interpolation of Lambda
    lambdaj = (1-(1:mAB)/mAB).*lambda0 + (1:mAB)/mAB.*lambda;

    %%%%% NN
    tic
    % For subdomain B
    for j = 1:mAB
        fb(Set_load_B)= Load_B((step-1+j)*dtb); fb(Set_load_B)= Load_B((step-1+j)*dtb);
        lambdaB(:,j) = lambdaj(:,j) + double(NN_lambda(NNnet,da,va,aa,db,vb,ab,lambda0,fa,fb,j*dtb,MIanode,MIbnode,MInode,caI,cbI,Idof_A,Idof_B,nI));
        b1b=(fb - cbT*lambdaB(:,j) - Db*(vb + a2b*ab) - Kb*(db+a3b*vb+a4b*ab));
        if diagMb1 == 1 % Mb1 is diagonal matrix 
            abbar = invMb1.*b1b;
        else
            if solve_opt==0
                abbar=UMb1\(LMb1\b1b);
            elseif solve_opt==0.5
                abbar=UMb1\(LMb1\(PMb1*b1a));
            elseif solve_opt==1
                abbar=Mb1\b1b;
            elseif solve_opt==3
                abbar=invMb1*b1b;
            else
                [abbar,~]=pcg(Mb1,b1b,TOL,MAXIT);
            end 
        end
        vbbar = vb + a2b*ab + a0b*abbar;
        dbbar = db + a3b*vb + a4b*ab + a1b*abbar;
        ab = abbar; vb = vbbar; db = dbbar;
        if j==1
            dbj = db; vbj = vb; abj = ab;
        else
            dbj = [dbj,db]; vbj = [vbj,vb]; abj = [abj,ab];
        end
    end
    % For subdomain A
    b1a = b1a - caT*lambdaB(:,end);
    if diagMa1 == 1 % Ma1 is diagonal matrix 
        aabar = invMa1.*b1a;
    else
        if solve_opt==0
            aabar=UMa1\(LMa1\b1a);
        elseif solve_opt==0.5
            aabar=UMa1\(LMa1\(PMa1*b1a));
        elseif solve_opt==1
            aabar=Ma1\b1a;
        elseif solve_opt==3
            aabar=invMa1*b1a;
        else
            [aabar,~]=pcg(Ma1,b1a,TOL,MAXIT);
        end 
    end
    vabar = va + a2a*aa + a0a*aabar;
    dabar = da + a3a*va + a4a*aa + a1a*aabar;  
    aa = aabar; va = vabar; da = dabar;
    ElapsedTime.Time_NN = ElapsedTime.Time_NN + toc;
    
    % Save the data   
    da_history(step+1,:) = da(Nset_Save_da);
    va_history(step+1,:) = va(Nset_Save_va);
    aa_history(step+1,:) = aa(Nset_Save_aa);
    for j=1:mAB
        db_history(1+mAB*(step-1)+j,:) = dbj(Nset_Save_db,j);
        vb_history(1+mAB*(step-1)+j,:) = vbj(Nset_Save_vb,j);
        ab_history(1+mAB*(step-1)+j,:) = abj(Nset_Save_ab,j);
        lambda_history(1+mAB*(step-1)+j,:) = lambdaB(Nset_Save_lambda,j);
    end
end
ElapsedTime.Total = ElapsedTime.Time_STS_ini + ElapsedTime.Time_STS_1step + ElapsedTime.Time_STS_2step - ElapsedTime.Time_STS_3step + ElapsedTime.Time_NN