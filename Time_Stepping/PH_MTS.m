function [time_dta,time_dtb,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,Time_MTS,Time_MTS_ini,Time_MTS_1step,Time_MTS_2step,Time_MTS_3step,Time_MTS_4step] = ...
            PH_MTS(deltaA,deltaB,alphaA,alphaB,mAB,dta,T, ... % Newmark parameters / time ratio / time step size / total time
            Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
            Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
            da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
            Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt) % save data
%%%%%%%% Newmark schemes
% PH method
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

%%% 2nd step: MY = C'
% For subdomain A
Y1a=caT;
if diagMa1 == 1 % Ma1 is diagonal matrix 
    Yaa = invMa1.*Y1a;
else
    if solve_opt==0
        Yaa=UMa1\(LMa1\Y1a);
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
if solve_opt == 2
    Yab=ndSparse(zeros(nb,nI,mAB));
else
    Yab=zeros(nb,nI,mAB);
end
Yvb=Yab; Ydb=Yab;
Yabold = zeros(nb,nI); Yvbold = zeros(nb,nI); Ydbold = zeros(nb,nI);
for j=1:mAB
    Y1b = j/mAB*cbT;    
    Y1b = Y1b - Db*(Yvbold + a2b*Yabold) ...
          - Kb*(Ydbold+a3b*Yvbold+a4b*Yabold); 
    if diagMb1 == 1 % Mb1 is diagonal matrix 
        Yabnew = invMb1.*Y1b;
    else
        if solve_opt==0
            Yabnew=UMb1\(LMb1\Y1b);
        elseif solve_opt==1
            Yabnew=Mb1\Y1b;
        elseif solve_opt==3
            Yabnew=invMb1*Y1b;
        else
            Yabnew = zeros(nb,nI);
            for ind = 1:nI
                [Yabnew(:,ind),~]=pcg(Mb1,Y1b(:,ind),TOL,MAXIT);
            end
        end   
    end
    Yvbnew = Yvbold+a2b*Yabold+a0b*Yabnew;
    Ydbnew = Ydbold+a3b*Yvbold+a4b*Yabold+a1b*Yabnew;

    Yab(:,:,j) = Yabnew;    Yvb(:,:,j) = Yvbnew;    Ydb(:,:,j) = Ydbnew;
    Yabold = Yabnew;    Yvbold = Yvbnew;    Ydbold = Ydbnew;
end

% Construct Hmat matrix
Hmat = cb*Yvbnew+ca*Yva;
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
    b1a=(fa - Da*(va + a2a*aa) - Ka*(da+a3a*va+a4a*aa));
    if diagMa1 == 1 % Ma1 is diagonal matrix 
        aabar = invMa1.*b1a;
    else
        if solve_opt==0
            aabar=UMa1\(LMa1\b1a);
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
    abbar=zeros(nb,mAB); vbbar=abbar; dbbar=abbar;
    abbarold = ab; vbbarold = vb; dbbarold = db;
    for j=1:mAB
        fa(Set_load_A)= Load_A((step-1)*dta+j*dtb);
        Ltilde= ca*fa;
        fa(Set_load_A)= Load_A((step)*dta);
        % Ltilde = Ltilde - j/mAB*ca*fa - ca*(1-j/mAB)*(Ma*aa + Da*va + Ka*da);
        Ltilde = Ltilde - j/mAB*ca*fa;
        fa(Set_load_A)= Load_A((step-1)*dta);
        Ltilde = Ltilde - (1-j/mAB)*(ca*fa - lambda);
        fb(Set_load_B) = Load_B((step-1)*dta+j*dtb);
        b1b=(fb - cbT*Ltilde - Db*(vbbarold + a2b*abbarold) ...
            - Kb*(dbbarold+a3b*vbbarold+a4b*abbarold));
        if diagMb1 == 1 % Mb1 is diagonal matrix 
            abbarnew = invMb1.*b1b;
        else
            if solve_opt==0
                abbarnew=UMb1\(LMb1\b1b);
            elseif solve_opt==1
                abbarnew=Mb1\b1b;
            elseif solve_opt==3
                abbarnew=invMb1*b1b;
            else
                [abbarnew,~]=pcg(Mb1,b1b,TOL,MAXIT);
            end  
        end
        vbbarnew = vbbarold + a2b*abbarold + a0b*abbarnew;
        dbbarnew = dbbarold + a3b*vbbarold + a4b*abbarold + a1b*abbarnew;    

        abbar(:,j) = abbarnew;    vbbar(:,j) = vbbarnew;    dbbar(:,j) = dbbarnew;
        abbarold = abbarnew;    vbbarold = vbbarnew;    dbbarold = dbbarnew;
    end
    Time_MTS_1step = Time_MTS_1step + toc;
    tic
    %%% 3rd step: BY labmda = -FI + B zbar         
    % Calculate Lagrange multipliers
    % Construct Hrhs vector
    Hrhs = cb*vbbarnew+ca*vabar;
    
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
    %%% 4th step: z'=-Y*lambda
    % Update subdomain A
    tic
    aa = aabar - Yaa*lambda;
    va = vabar - Yva*lambda;
    da = dabar - Yda*lambda;
    % Update subdomain B
    db=dbbarnew - Ydbnew*lambda;
    vb=vbbarnew - Yvbnew*lambda;
    ab=abbarnew - Yabnew*lambda;
    Time_MTS_4step = Time_MTS_4step + toc; 
    abj=zeros(nb,mAB); vbj=abj; dbj=abj;
    for j = 1:mAB
        abj(:,j) = abbar(:,j) - Yab(:,:,j)*lambda;
        vbj(:,j) = vbbar(:,j) - Yvb(:,:,j)*lambda;
        dbj(:,j) = dbbar(:,j) - Ydb(:,:,j)*lambda;
    end
    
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