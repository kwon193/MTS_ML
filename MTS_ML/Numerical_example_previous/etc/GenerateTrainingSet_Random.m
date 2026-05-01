% Generate trainning set from solution using conventional MTS method

switch 1
    case 1
        aa0 = aa_history(1:end-1,NNnet.doffreeA);       va0 = va_history(1:end-1,NNnet.doffreeA);       da0 = da_history(1:end-1,NNnet.doffreeA);
        if contains(funcName,'NN_STS') && mAB ~= 1
            ab0 = ab_history(1:end-1,NNnet.doffreeB);  vb0 = vb_history(1:end-1,NNnet.doffreeB);  db0 = db_history(1:end-1,NNnet.doffreeB);
        else
            ab0 = ab_history(1+mAB:mAB:end,NNnet.doffreeB);  vb0 = vb_history(1+mAB:mAB:end,NNnet.doffreeB);  db0 = db_history(1+mAB:mAB:end,NNnet.doffreeB);
        end
        switch 'forward'
            case 'forward'
                va1 = va0 + dta*aa0; da1 = da0 + dta*(va1+va0)/2;
                vb1 = vb0 + dta*ab0; db1 = db0 + dta*(vb1+vb0)/2;
        end
        aIa0 = aa0(:,NNnet.dofInIA); vIa0 = va0(:,NNnet.dofInIA); dIa0 = da0(:,NNnet.dofInIA); 
        aIb0 = ab0(:,NNnet.dofInIB); vIb0 = vb0(:,NNnet.dofInIB); dIb0 = db0(:,NNnet.dofInIB);
        vIa1 = va1(:,NNnet.dofInIA); dIa1 = da1(:,NNnet.dofInIA); vIb1 = vb1(:,NNnet.dofInIB); dIb1 = db1(:,NNnet.dofInIB);
        fa0 = zeros(na,1); fa0(Set_load_A) = Load_A(time_dta(1))'; fa0 = fa0';
        fb0 = zeros(nb,1); fb0(Set_load_B) = Load_B(time_dta(1))'; fb0 = fb0';
        fa1 = zeros(na,1); fa1(Set_load_A) = Load_A(time_dta(2))'; fa1 = fa1';
        fb1 = zeros(nb,1); fb1(Set_load_B) = Load_B(time_dta(2))'; fb1 = fb1';
        fIa0 = full(fa0(Idof_A)); fIb0 = full(fb0(Idof_B)); 
        fIa1 = full(fa1(Idof_A)); fIb1 = full(fb1(Idof_B)); 
        finta0 = NNnet.Da*va0' + NNnet.Ka*da0'; fintb0 = NNnet.Db*vb0' + NNnet.Kb*db0';
        finta1 = NNnet.Da*va1' + NNnet.Ka*da1'; fintb1 = NNnet.Db*vb1' + NNnet.Kb*db1';
        fintIa0 = finta0(NNnet.dofInIA,:)'; fintIb0 = fintb0(NNnet.dofInIB,:)';
        fintIa1 = finta1(NNnet.dofInIA,:)'; fintIb1 = fintb1(NNnet.dofInIB,:)';
        lambda0 = lambda_history(1:end-1,:);
        lambda1 = lambda_history(2:end,:);
        dlambda = lambda1 - lambda0;
        
        caI = full(diag(ca(1:nI,Idof_A(1:nI))));
        cbI = full(diag(cb(1:nI,Idof_B(1:nI))));
        
        if contains(funcName,'NN_STS') && mAB ~= 1
            lambda_history_STS = interp1(time_lambda_STS,lambda_history_STS,time_lambda);
            lambda1_STS = lambda_history_STS(2:end,:);
        else
            lambda1_STS = lambda1;
        end


    
end