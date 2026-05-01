solve_opt = 0; % solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradientv
SAV.qmax = 2;
nsub = 1;
ParaA.show_sub_stage_opt = 0; % 1: show / 0: off
ParaB.show_sub_stage_opt = 0; % 1: show / 0: off
recomput_L = 0; % 1: recompute Lagrange multipliers / 0: No
SAV.option = 0;

famax = fa; famax(Set_load_A) = max(Load_A((0:dta/mAB:T)),[],2);
fbmax = fb; fbmax(Set_load_B) = max(Load_B((0:dta/mAB:T)),[],2);
fmax = zeros(na+nb-nI,1); fmax(S2WAdof) = famax; fmax(S2WBdof) = fbmax;
dmax = 2*(K\fmax);
Emax = 0.5*dmax'*K*dmax;
SAV.c0 = 1e4*Emax;


% MTS methods 
switch 1
    case 1 % TR
        Newmark_gammaA = 0.5; Newmark_betaA = 0.25; Newmark_gammaB = 0.5; Newmark_betaB = 0.25;
                alphamA = 0; alphafA = 0; gammaA=Newmark_gammaA; betaA = Newmark_betaA;
                ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = betaA; ParaA.lambda4 = 1; ParaA.lambda5 = gammaA;
                ParaA.W1 = 1-alphafA; ParaA.W1L1 = 1-alphafA; ParaA.W2L2 = 0.5*(1-alphafA); ParaA.W3L3 = betaA*(1-alphafA); ParaA.W1L4 = 1-alphafA; ParaA.W2L5 = gammaA*(1-alphafA); ParaA.W1L6 = 1-alphamA;
                TI_typeA = 'GS4_scheme'; ParaA.p = 1;        ParaA.alphaf = ParaA.W1;        ParaA.g = 1;
                
                alphamB = 0; alphafB = 0; gammaB = Newmark_gammaB; betaB = Newmark_betaB;
                ParaB.lambda1 = 1; ParaB.lambda2 = 0.5; ParaB.lambda3 = betaB; ParaB.lambda4 = 1; ParaB.lambda5 = gammaB;
                ParaB.W1 = 1-alphafB; ParaB.W1L1 = 1-alphafB; ParaB.W2L2 = 0.5*(1-alphafB); ParaB.W3L3 = betaB*(1-alphafB); ParaB.W1L4 = 1-alphafB; ParaB.W2L5 = gammaB*(1-alphafB); ParaB.W1L6 = 1-alphamB;
                TI_typeB = 'GS4_scheme'; ParaB.p = 1;        ParaB.alphaf = ParaB.W1;        ParaB.g = 1;
        
                I.pI = 1; I.g = 1;
                I.ghat = 1; I.B = [0 1 0];
                I.Ltype = 'Polynomial'; % Polynomial ...
                I.Btype = 'SimpleLinear'; % SimpleLinear / Polynomial / Polynomial_include_stage ...
    case 2 % U0V0(0,1,0)
        rhominA = 0; rhomaxA = 1; rhosA = 0;
        ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = 1/(1+rhominA)/(1+rhomaxA);
        ParaA.lambda4 = 1; ParaA.lambda5 = (3+rhominA+rhomaxA-rhominA*rhomaxA)/2/(1+rhominA)/(1+rhomaxA);
        ParaA.W1 = 1/(1+rhosA); ParaA.W1L1 = 1/(1+rhosA); ParaA.W2L2 = 1/2/(1+rhosA); ParaA.W3L3 = 1/(1+rhominA)/(1+rhomaxA)/(1+rhosA);
        ParaA.W1L4 = 1/(1+rhosA); ParaA.W2L5 = (3+rhominA+rhomaxA-rhominA*rhomaxA)/2/(1+rhominA)/(1+rhomaxA)/(1+rhosA); ParaA.W1L6 = (2+rhominA+rhomaxA+rhosA-rhominA*rhomaxA*rhosA)/(1+rhominA)/(1+rhomaxA)/(1+rhosA);
        TI_typeA = 'GS4_scheme'; ParaA.p = 1;        ParaA.alphaf = ParaA.W1;        ParaA.g = 1;
        
        rhominB = 0; rhomaxB = 1; rhosB = 0;
        ParaB.lambda1 = 1; ParaB.lambda2 = 0.5; ParaB.lambda3 = 1/(1+rhominB)/(1+rhomaxB);
        ParaB.lambda4 = 1; ParaB.lambda5 = (3+rhominB+rhomaxB-rhominB*rhomaxB)/2/(1+rhominB)/(1+rhomaxB);
        ParaB.W1 = 1/(1+rhosB); ParaB.W1L1 = 1/(1+rhosB); ParaB.W2L2 = 1/2/(1+rhosB); ParaB.W3L3 = 1/(1+rhominB)/(1+rhomaxB)/(1+rhosB);
        ParaB.W1L4 = 1/(1+rhosB); ParaB.W2L5 = (3+rhominB+rhomaxB-rhominB*rhomaxB)/2/(1+rhominB)/(1+rhomaxB)/(1+rhosB); ParaB.W1L6 = (2+rhominB+rhomaxB+rhosB-rhominB*rhomaxB*rhosB)/(1+rhominB)/(1+rhomaxB)/(1+rhosB);
        TI_typeB = 'GS4_scheme'; ParaB.p = 1;        ParaB.alphaf = ParaB.W1;        ParaB.g = 1;

        I.pI = 1; I.g = 1;
        I.ghat = 1; I.B = [0 1 0];
        I.Ltype = 'Polynomial'; % Polynomial ...
        I.Btype = 'SimpleLinear'; % SimpleLinear / Polynomial / Polynomial_include_stage ...
    
    case 3 % TSTR
        Newmark_gammaA = 0.5; Newmark_betaA = 0.25; Newmark_gammaB = 0.5; Newmark_betaB = 0.25;
                alphamA = 0; alphafA = 0; gammaA=Newmark_gammaA; betaA = Newmark_betaA;
                ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = betaA; ParaA.lambda4 = 1; ParaA.lambda5 = gammaA;
                ParaA.W1 = 1-alphafA; ParaA.W1L1 = 1-alphafA; ParaA.W2L2 = 0.5*(1-alphafA); ParaA.W3L3 = betaA*(1-alphafA); ParaA.W1L4 = 1-alphafA; ParaA.W2L5 = gammaA*(1-alphafA); ParaA.W1L6 = 1-alphamA;
                TI_typeA = 'TSGS4_scheme'; ParaA.p = 2;        ParaA.alphaf = ParaA.W1;        ParaA.g = [0.5 1];
                
                alphamB = 0; alphafB = 0; gammaB = Newmark_gammaB; betaB = Newmark_betaB;
                ParaB.lambda1 = 1; ParaB.lambda2 = 0.5; ParaB.lambda3 = betaB; ParaB.lambda4 = 1; ParaB.lambda5 = gammaB;
                ParaB.W1 = 1-alphafB; ParaB.W1L1 = 1-alphafB; ParaB.W2L2 = 0.5*(1-alphafB); ParaB.W3L3 = betaB*(1-alphafB); ParaB.W1L4 = 1-alphafB; ParaB.W2L5 = gammaB*(1-alphafB); ParaB.W1L6 = 1-alphamB;
                TI_typeB = 'TSGS4_scheme'; ParaB.p = 2;        ParaB.alphaf = ParaB.W1;        ParaB.g = [0.5 1];
        
                I.pI = 2; I.g = [0.5 1];
                I.ghat = [1;1]; I.B = [0 1 0; 0 0 1];
                I.Ltype = 'Polynomial'; % Polynomial ...
                I.Btype = 'SimpleLinear'; % SimpleLinear / Polynomial / Polynomial_include_stage ...

            ParaA.show_sub_stage_opt = 1; % 1: show / 0: off
            ParaB.show_sub_stage_opt = 1; % 1: show / 0: off

            nsub = 2;
    case 4 % TS-U0V0(0,1,0)
        rhominA = 0; rhomaxA = 1; rhosA = 0;
        ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = 1/(1+rhominA)/(1+rhomaxA);
        ParaA.lambda4 = 1; ParaA.lambda5 = (3+rhominA+rhomaxA-rhominA*rhomaxA)/2/(1+rhominA)/(1+rhomaxA);
        ParaA.W1 = 1/(1+rhosA); ParaA.W1L1 = 1/(1+rhosA); ParaA.W2L2 = 1/2/(1+rhosA); ParaA.W3L3 = 1/(1+rhominA)/(1+rhomaxA)/(1+rhosA);
        ParaA.W1L4 = 1/(1+rhosA); ParaA.W2L5 = (3+rhominA+rhomaxA-rhominA*rhomaxA)/2/(1+rhominA)/(1+rhomaxA)/(1+rhosA); ParaA.W1L6 = (2+rhominA+rhomaxA+rhosA-rhominA*rhomaxA*rhosA)/(1+rhominA)/(1+rhomaxA)/(1+rhosA);
        TI_typeA = 'TSGS4_scheme'; ParaA.p = 2;        ParaA.alphaf = ParaA.W1;        ParaA.g = [0.5 1];
        
        rhominB = 0; rhomaxB = 1; rhosB = 0;
        ParaB.lambda1 = 1; ParaB.lambda2 = 0.5; ParaB.lambda3 = 1/(1+rhominB)/(1+rhomaxB);
        ParaB.lambda4 = 1; ParaB.lambda5 = (3+rhominB+rhomaxB-rhominB*rhomaxB)/2/(1+rhominB)/(1+rhomaxB);
        ParaB.W1 = 1/(1+rhosB); ParaB.W1L1 = 1/(1+rhosB); ParaB.W2L2 = 1/2/(1+rhosB); ParaB.W3L3 = 1/(1+rhominB)/(1+rhomaxB)/(1+rhosB);
        ParaB.W1L4 = 1/(1+rhosB); ParaB.W2L5 = (3+rhominB+rhomaxB-rhominB*rhomaxB)/2/(1+rhominB)/(1+rhomaxB)/(1+rhosB); ParaB.W1L6 = (2+rhominB+rhomaxB+rhosB-rhominB*rhomaxB*rhosB)/(1+rhominB)/(1+rhomaxB)/(1+rhosB);
        TI_typeB = 'TSGS4_scheme'; ParaB.p = 2;        ParaB.alphaf = ParaB.W1;        ParaB.g = [0.5 1];
        
            I.pI = 2; I.g = [0.5 1];
            I.ghat = [1;1]; I.B = [0 1 0; 0 0 1];
            I.Ltype = 'Polynomial'; % Polynomial ...
            I.Btype = 'SimpleLinear'; % SimpleLinear / Polynomial / Polynomial_include_stage ...

        ParaA.show_sub_stage_opt = 1; % 1: show / 0: off
        ParaB.show_sub_stage_opt = 1; % 1: show / 0: off
    end

[time_dta,time_dtb,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,ElapsedTime] = ...
        Coupling_TI_schemes(TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
        mAB,dta*nsub,T, ... % time ratio / time step size / total time
        Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
        Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
        da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
        Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt,1,recomput_L);

