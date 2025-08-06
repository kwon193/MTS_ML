function [time_dta,time_dtb,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,Time_MTS,Time_MTS_ini,Time_MTS_1step,Time_MTS_2step,Time_MTS_3step,Time_MTS_4step] = ...
            GC_MTS(gammaA,gammaB,betaA,betaB,mAB,dta,T, ... % Newmark parameters / time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
            Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt) % save data
%%%%%%%% Newmark schemes
% GC method
ca = -ca; cb = -cb;
% S.B. Kwon (05/11/21)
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
db_history = zeros(num_t+1,length(Nset_Save_db));
vb_history = zeros(num_t+1,length(Nset_Save_vb));
ab_history = zeros(num_t+1,length(Nset_Save_ab));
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
alphaA = gammaA*dta; alphaB = gammaB*dtb;

Ma1 = (Ma + alphaA*Da + betaA*dta^2*Ka);
Mb1 = (Mb + alphaB*Db + betaB*dtb^2*Kb);

diagMa1 = 0; diagMb1 = 0;
if isdiag(Ma1)
    diagMa1 = 1; invMa1 = 1./diag(Ma1);
else
    if solve_opt==0 % LU
        [LMa1,UMa1]=lu(Ma1);
    elseif solve_opt==3 % inverse
        invMa1 = inv(Ma1);
    end
end
if isdiag(Mb1)
    diagMb1 = 1; invMb1 = 1./diag(Mb1);
else
    if solve_opt==0 % LU
        [LMb1,UMb1]=lu(Mb1);
    elseif solve_opt==3 % inverse
        invMb1 = inv(Mb1);
    end

end
Time_MTS_ini = toc;

tic
% Construct Hmat matrix
if diagMa1 == 1 % Ma1 is diagonal matrix 
    Ya = invMa1.*caT;
else
    if solve_opt==0
        Ya = UMa1\(LMa1\caT);
    elseif solve_opt==1
        Ya = Ma1\caT;
    elseif solve_opt==3
        Ya = invMa1*caT;
    else
        Ya = zeros(na,nI);
        for ind = 1:nI
            [Ya(:,ind),~]=pcg(Ma1,ca(ind,:)',TOL,MAXIT);
        end        
    end
end
if diagMb1 == 1 % Mb1 is diagonal matrix 
    Yb = invMb1.*cbT;
else
    if solve_opt==0
        Yb = UMb1\(LMb1\cbT);
    elseif solve_opt==1
        Yb = Mb1\cbT;
    elseif solve_opt==3
        Yb = invMb1*cbT;
    else
        Yb = zeros(nb,nI);
        for ind = 1:nI
            [Yb(:,ind),~]=pcg(Mb1,cb(ind,:)',TOL,MAXIT);
        end
    end
end
Hmat = alphaA*ca*Ya + alphaB*cb*Yb;

if solve_opt==0 % LU
    [LHmat,UHmat]=lu(Hmat);
elseif solve_opt==3
    invHmat = inv(Hmat);
end

Time_MTS_2step = toc;

Time_MTS_1step = 0;
Time_MTS_3step = 0; Time_MTS_4step = 0;
tic
for step=1:num_t
    %%% 1st step: M zbar = F
    % For subdomain A
    fa(Set_load_A)= Load_A((step)*dta);
    Ra = (fa - Da*(va + (1-gammaA)*dta*aa) - Ka*(da + dta*va + dta^2*(0.5-betaA)*aa));    
    if diagMa1 == 1 % Ma1 is diagonal matrix 
        aabar = invMa1.*Ra;
    else
        if solve_opt==0
            aabar = UMa1\(LMa1\Ra);
        elseif solve_opt==1
            aabar = Ma1\Ra;
        elseif solve_opt==3
            aabar = invMa1*Ra;
        else
            [aabar,~]=pcg(Ma1,Ra,TOL,MAXIT);
        end
    end
    dabar = da + dta*va + dta^2*(0.5-betaA)*aa + betaA*dta^2*aabar;
    vabar = va + dta*(1-gammaA)*aa + gammaA*dta*aabar;
    
    % For subdomain B 
    abj=zeros(nb,mAB); vbj=abj; dbj=abj;
    Time_MTS_1step = Time_MTS_1step + toc; 
    tic;
    abjold = ab; vbjold = vb; dbjold = db;
    for j=1:mAB
        fb(Set_load_B) = Load_B((step-1)*dta+j*dtb);
        Rb = (fb - Db*(vbjold + (1-gammaB)*dtb*abjold) - Kb*(dbjold + dtb*vbjold + dtb^2*(0.5-betaB)*abjold));        
        if diagMb1 == 1 % Mb1 is diagonal matrix
            abbar = invMb1.*Rb;
        else
            if solve_opt==0
                abbar = UMb1\(LMb1\Rb);
            elseif solve_opt==1
                abbar = Mb1\Rb;
            elseif solve_opt==3
                abbar = invMb1*Rb;
            else
                [abbar,~]=pcg(Mb1,Rb,TOL,MAXIT);
            end
        end
        dbbar = dbjold + dtb*vbjold + dtb^2*(0.5-betaB)*abjold + betaB*dtb^2*abbar;
        vbbar = vbjold + dtb*(1-gammaB)*abjold + gammaB*dtb*abbar;

        Time_MTS_1step = Time_MTS_1step + toc; 
        tic;
        Hrhs = -(cb*vbbar + ca*(j/mAB*vabar+(1-j/mAB)*(va-alphaA*Ya*lambda)));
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
        tic;
        % Update subdomain B
        abp = Yb*lambda;
        dbp = betaB*dtb^2*abp;
        vbp = gammaB*dtb*abp;

        ab = abbar + abp;
        vb = vbbar + vbp;
        db = dbbar + dbp;
        
        abj(:,j) = ab; vbj(:,j) = vb; dbj(:,j) = db; 
        abjold = ab; vbjold = vb; dbjold = db;
        Time_MTS_4step = Time_MTS_4step + toc; 
        tic;
    end
    
    aap = Ya*lambda;
    dap = betaA*dta^2*aap;
    vap = gammaA*dta*aap;    
    
    % Update subdomain A
    aa = aabar + aap;
    va = vabar + vap;
    da = dabar + dap;
    Time_MTS_4step = Time_MTS_4step + toc; 
    % Save the data   
    da_history(step+1,:) = da(Nset_Save_da);
    va_history(step+1,:) = va(Nset_Save_va);
    aa_history(step+1,:) = aa(Nset_Save_aa);
    for j=1:mAB
        db_history(1+mAB*(step-1)+j,:) = dbj(Nset_Save_db,j);
        vb_history(1+mAB*(step-1)+j,:) = vbj(Nset_Save_vb,j);
        ab_history(1+mAB*(step-1)+j,:) = abj(Nset_Save_ab,j);
    end
    lambda_history(step+1,:) = lambda(Nset_Save_lambda);
    tic
end
Time_MTS = Time_MTS_1step + Time_MTS_2step + Time_MTS_3step + Time_MTS_4step;