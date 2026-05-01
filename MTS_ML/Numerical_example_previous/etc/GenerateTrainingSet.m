% Generate trainning set from solution using conventional MTS method

% for DataSet_opt in {1,2,3,5,6,7}
aa0_A = aa_history(2:end-1,:); va0_A = va_history(2:end-1,:); da0_A = da_history(2:end-1,:);
ab0_A = ab_history(1+mAB:mAB:end-mAB,:); vb0_A = vb_history(1+mAB:mAB:end-mAB,:); db0_A = db_history(1+mAB:mAB:end-mAB,:);


aam1 = aa_history(1:end-2,NNnet.doffreeA);       vam1 = va_history(1:end-2,NNnet.doffreeA);       dam1 = da_history(1:end-2,NNnet.doffreeA);
aa0 = aa_history(2:end-1,NNnet.doffreeA);       va0 = va_history(2:end-1,NNnet.doffreeA);       da0 = da_history(2:end-1,NNnet.doffreeA);
if contains(funcName,'NN_STS') && mAB ~= 1
    abm1 = ab_history(1:end-2,NNnet.doffreeB); vbm1 = vb_history(1:end-2,NNnet.doffreeB); dbm1 = db_history(1:end-2,NNnet.doffreeB);
    ab0 = ab_history(2:end-1,NNnet.doffreeB);  vb0 = vb_history(2:end-1,NNnet.doffreeB);  db0 = db_history(2:end-1,NNnet.doffreeB);
else
    abm1 = ab_history(1:mAB:end-2*mAB,NNnet.doffreeB); vbm1 = vb_history(1:mAB:end-2*mAB,NNnet.doffreeB); dbm1 = db_history(1:mAB:end-2*mAB,NNnet.doffreeB);
    ab0 = ab_history(1+mAB:mAB:end-mAB,NNnet.doffreeB);  vb0 = vb_history(1+mAB:mAB:end-mAB,NNnet.doffreeB);  db0 = db_history(1+mAB:mAB:end-mAB,NNnet.doffreeB);
end
switch 'forward'
    case 'forward'
        va1 = va0 + dta*aa0; da1 = da0 + dta*(va1+va0)/2;
        vb1 = vb0 + dta*ab0; db1 = db0 + dta*(vb1+vb0)/2;
    case 'centeral'
        va1 = vam1 + 2*dta*aa0; da1 = dam1 + 2*dta*va0;
        vb1 = vbm1 + 2*dta*ab0; db1 = dbm1 + 2*dta*vb0;
end
aIa0 = aa0(:,NNnet.dofInIA); vIa0 = va0(:,NNnet.dofInIA); dIa0 = da0(:,NNnet.dofInIA); 
aIb0 = ab0(:,NNnet.dofInIB); vIb0 = vb0(:,NNnet.dofInIB); dIb0 = db0(:,NNnet.dofInIB);
vIa1 = va1(:,NNnet.dofInIA); dIa1 = da1(:,NNnet.dofInIA); vIb1 = vb1(:,NNnet.dofInIB); dIb1 = db1(:,NNnet.dofInIB);
fa1 = repmat(fa,1,length(time_dta)); fa1(Set_load_A,:) = Load_A(time_dta)'; fa1 = fa1';
fb1 = repmat(fb,1,length(time_dta)); fb1(Set_load_B,:) = Load_B(time_dta)'; fb1 = fb1';
fIa0 = full(fa1(2:end-1,Idof_A)); fIb0 = full(fb1(2:end-1,Idof_B)); 
fIa1 = full(fa1(3:end,Idof_A)); fIb1 = full(fb1(3:end,Idof_B)); 
finta0 = NNnet.Da*va0' + NNnet.Ka*da0'; fintb0 = NNnet.Db*vb0' + NNnet.Kb*db0';
finta1 = NNnet.Da*va1' + NNnet.Ka*da1'; fintb1 = NNnet.Db*vb1' + NNnet.Kb*db1';
fintIa0 = finta0(NNnet.dofInIA,:)'; fintIb0 = fintb0(NNnet.dofInIB,:)';
fintIa1 = finta1(NNnet.dofInIA,:)'; fintIb1 = fintb1(NNnet.dofInIB,:)';
lambda0 = lambda_history(2:end-1,:);
lambda1 = lambda_history(3:end,:);
dlambda = lambda1 - lambda0;


abarA = (fIa1-fintIa1)./repmat(MIanode',size(fIa1,1),1);
abarB = (fIb1-fintIb1)./repmat(MIbnode',size(fIb1,1),1);
alambda = lambda1./repmat(MInode',size(fIa1,1),1);

% fa1N = full(fa1(3:end,Set_load_A));
% fb1N = full(fb1(3:end,Set_load_B));
% f1N = [fa1N, fb1N];
f1N = fext(time_dta(3:end));


caI = full(diag(ca(1:nI,Idof_A(1:nI))));
cbI = full(diag(cb(1:nI,Idof_B(1:nI))));

da1_e = da_history(3:end,NNnet.doffreeA); va1_e = va_history(3:end,NNnet.doffreeA); aa1_e = aa_history(3:end,NNnet.doffreeA);
db1_e = db_history(1+2*mAB:mAB:end,NNnet.doffreeA); vb1_e = vb_history(1+2*mAB:mAB:end,NNnet.doffreeA); ab1_e = ab_history(1+2*mAB:mAB:end,NNnet.doffreeA);

dI = (da1_e(:,NNnet.dofInIA) + db1_e(:,NNnet.dofInIB))/2;
vI = (va1_e(:,NNnet.dofInIA) + vb1_e(:,NNnet.dofInIB))/2;
aIa = aa1_e(:,NNnet.dofInIA); aIb = ab1_e(:,NNnet.dofInIB);

if contains(funcName,'NN_STS') && mAB ~= 1
    lambda_history_STS = interp1(time_lambda_STS,lambda_history_STS,time_lambda);
    lambda1_STS = lambda_history_STS(3:end,:);
else
    lambda1_STS = lambda1;
end

% for DataSet_opt in {4}
if DataSet_opt == 4
    dam1_nI = da_history(1:end-2,NNnet.dof_nIA)';     dbm1_nI = db_history(1:mAB:end-2*mAB,NNnet.dof_nIB)'; 
    dam1_nnI = da_history(1:end-2,NNnet.dof_nnIA)';   dbm1_nnI = db_history(1:mAB:end-2*mAB,NNnet.dof_nnIB)'; 
    da_I = da_history(2:end-1,NNnet.dof_IA)';         db_I = db_history(1+mAB:mAB:end-mAB,NNnet.dof_IB)';
    da_nI = da_history(2:end-1,NNnet.dof_nIA)';       db_nI = db_history(1+mAB:mAB:end-mAB,NNnet.dof_nIB)';
    da_nnI = da_history(2:end-1,NNnet.dof_nnIA)';     db_nnI = db_history(1+mAB:mAB:end-mAB,NNnet.dof_nnIB)';
    da1_nI = da_history(3:end,NNnet.dof_nIA)';        db1_nI = db_history(1+2*mAB:mAB:end,NNnet.dof_nIB)';
    va_I = va_history(2:end-1,NNnet.dof_IA)';         vb_I = vb_history(1+mAB:mAB:end-mAB,NNnet.dof_IB)';
    va_nnI = va_history(2:end-1,NNnet.dof_nnIA)';     vb_nnI = vb_history(1+mAB:mAB:end-mAB,NNnet.dof_nnIB)';
    aa_I = aa_history(2:end-1,NNnet.dof_IA)';         ab_I = ab_history(1+mAB:mAB:end-mAB,NNnet.dof_IB)';
    aa_nnI = aa_history(2:end-1,NNnet.dof_nnIA)';     ab_nnI = ab_history(1+mAB:mAB:end-mAB,NNnet.dof_nnIB)';
    dabar_nnI = 2*da_nnI - dam1_nnI + dta^2*aa_nnI;   dbbar_nnI = 2*db_nnI - dbm1_nnI + dta^2*ab_nnI;
    vabar_nnI = (dabar_nnI-dam1_nnI)/dta/2;  vbbar_nnI = (dbbar_nnI-dbm1_nnI)/dta/2;
    fa1_ = repmat(fa,1,length(time_dta)); fa1_(Set_load_A,:) = Load_A(time_dta)'; fa1_ = fa1_';
    fb1_ = repmat(fb,1,length(time_dta)); fb1_(Set_load_B,:) = Load_B(time_dta)'; fb1_ = fb1_';
    lambda0_ = lambda_history(2:end-1,:)';
    aabar_nI = (fa1_(2:end-1,NNnet.dof_nIA)' - NNnet.caT_nI*lambda0_ - NNnet.Da_nI_nnI*dabar_nnI - NNnet.Ka_nI_nnI*vabar_nnI)./NNnet.Manode_nI;
    abbar_nI = (fb1_(2:end-1,NNnet.dof_nIB)' - NNnet.cbT_nI*lambda0_ - NNnet.Db_nI_nnI*dbbar_nnI - NNnet.Kb_nI_nnI*vbbar_nnI)./NNnet.Mbnode_nI;
    aahat_nI = 1/dta^2*(da1_nI-2*da_nI+dam1_nI); abhat_nI = 1/dta^2*(db1_nI-2*db_nI+dbm1_nI);
end