function lambda = NN_lambda(NNnet,da,va,aa,db,vb,ab,lambda0,fa,fb,...
                            dt,MIanode,MIbnode,MInode,caI,cbI,Idof_A,Idof_B,nI, ...
                            dam1,vam1,aam1,dbm1,vbm1,abm1,fa0,fb0,Set_load_A,Set_load_B)
if nargin < 20; dam1 = da; vam1 = va; aam1 = aa; dbm1 = db; vbm1 = vb; abm1 = ab; fa0 = fa; fb0 = fb; Set_load_A = NaN; Set_load_B = NaN; end
    switch NNnet.DataSet_opt
        case 1
            va1 = va(NNnet.doffreeA) + dt*aa(NNnet.doffreeA); da1 = da(NNnet.doffreeA) + dt*(va1+va(NNnet.doffreeA))/2;
            vb1 = vb(NNnet.doffreeB) + dt*ab(NNnet.doffreeB); db1 = db(NNnet.doffreeB) + dt*(vb1+vb(NNnet.doffreeB))/2;
            vIa1 = va1(NNnet.dofInIA); dIa1 = da1(NNnet.dofInIA); vIb1 = vb1(NNnet.dofInIB); dIb1 = db1(NNnet.dofInIB);
            finta1 = NNnet.Da*va1 + NNnet.Ka*da1; fintb1 = NNnet.Db*vb1 + NNnet.Kb*db1;
            fIa1 = fa(Idof_A); fIb1 = fb(Idof_B);                 
            fintIa1 = finta1(NNnet.dofInIA); fintIb1 = fintb1(NNnet.dofInIB);
            x = [vIa1,dIa1,vIb1,dIb1,(fIa1-fintIa1)./MIanode,(fIb1-fintIb1)./MIbnode];
            for idof = 1:nI
                temp = predict(NNnet.net(idof),(x(idof,:)-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:))*MInode(idof);
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                lambda(idof,1) = temp*NNnet.max(idof);
            end
        case 2
            aa0 = aa(NNnet.doffreeA); va0 = va(NNnet.doffreeA); da0 = da(NNnet.doffreeA);
            ab0 = ab(NNnet.doffreeB); vb0 = vb(NNnet.doffreeB); db0 = db(NNnet.doffreeB);
            switch 'forward'
                case 'forward'
                    va1 = va0 + dt*aa0; da1 = da0 + dt*(va1+va0)/2;
                    vb1 = vb0 + dt*ab0; db1 = db0 + dt*(vb1+vb0)/2;
                case 'centeral'
                    vam1 = vam1(NNnet.doffreeA); dam1 = dam1(NNnet.doffreeA);
                    vbm1 = vbm1(NNnet.doffreeB); dbm1 = dbm1(NNnet.doffreeB);
                    va1 = vam1 + 2*dt*aa0; da1 = dam1 + 2*dt*va0;
                    vb1 = vbm1 + 2*dt*ab0; db1 = dbm1 + 2*dt*vb0;
            end
            vIa1 = va1(NNnet.dofInIA); dIa1 = da1(NNnet.dofInIA); vIb1 = vb1(NNnet.dofInIB); dIb1 = db1(NNnet.dofInIB);
            finta1 = NNnet.Da*va1 + NNnet.Ka*da1; fintb1 = NNnet.Db*vb1 + NNnet.Kb*db1;
            fIa1 = fa(Idof_A); fIb1 = fb(Idof_B);                 
            fintIa1 = finta1(NNnet.dofInIA); fintIb1 = fintb1(NNnet.dofInIB);
            abarA = (fIa1-fintIa1)./MIanode;
            abarB = (fIb1-fintIb1)./MIbnode;
            x = [vIa1,dIa1,vIb1,dIb1,abarA,abarB];
            for idof = 1:nI
                temp = predict(NNnet.net(idof),(x(idof,:)-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:));
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                temp = temp*NNnet.max(idof);
                lambda(idof,1) = (temp + caI(idof)*abarA(idof) + cbI(idof)*abarB(idof))*MInode(idof);
            end
        case 3
            va1 = va(NNnet.doffreeA) + dt*aa(NNnet.doffreeA); da1 = da(NNnet.doffreeA) + dt*(va1+va(NNnet.doffreeA))/2;
            vb1 = vb(NNnet.doffreeB) + dt*ab(NNnet.doffreeB); db1 = db(NNnet.doffreeB) + dt*(vb1+vb(NNnet.doffreeB))/2;
            vIa1 = va1(NNnet.dofInIA); dIa1 = da1(NNnet.dofInIA); vIb1 = vb1(NNnet.dofInIB); dIb1 = db1(NNnet.dofInIB);
            finta1 = NNnet.Da*va1 + NNnet.Ka*da1; fintb1 = NNnet.Db*vb1 + NNnet.Kb*db1;
            fIa1 = fa(Idof_A); fIb1 = fb(Idof_B);                 
            fintIa1 = finta1(NNnet.dofInIA); fintIb1 = fintb1(NNnet.dofInIB);
            abarA = (fIa1-fintIa1)./MIanode;
            abarB = (fIb1-fintIb1)./MIbnode;
            x = [vIa1,dIa1,vIb1,dIb1,abarA,abarB];
            lambda = ((predict(NNnet.net,(x - NNnet.muX)./NNnet.sigmaX)*NNnet.sigmaL+NNnet.muL)*NNnet.max + caI.*abarA + cbI.*abarB).*MInode;
        case 4
            dam1_nI = dam1(NNnet.dof_nIA);   dbm1_nI = dbm1(NNnet.dof_nIB); 
            dam1_nnI = dam1(NNnet.dof_nnIA); dbm1_nnI = dbm1(NNnet.dof_nnIB); 
            da_I = da(NNnet.dof_IA);         db_I = db(NNnet.dof_IB);
            da_nI = da(NNnet.dof_nIA);       db_nI = db(NNnet.dof_nIB);
            da_nnI = da(NNnet.dof_nnIA);     db_nnI = db(NNnet.dof_nnIB);
            va_I = va(NNnet.dof_IA);         vb_I = vb(NNnet.dof_IB);
            va_nI = va(NNnet.dof_nIA);       vb_nI = vb(NNnet.dof_nIB);
            va_nnI = va(NNnet.dof_nnIA);     vb_nnI = vb(NNnet.dof_nnIB);
            aa_I = aa(NNnet.dof_IA);         ab_I = ab(NNnet.dof_IB);
            aa_nnI = aa(NNnet.dof_nnIA);     ab_nnI = ab(NNnet.dof_nnIB);
            dabar_nnI = 2*da_nnI - dam1_nnI + dt^2*aa_nnI; dbbar_nnI = 2*db_nnI - dbm1_nnI + dt^2*ab_nnI;
            vabar_nnI = (dabar_nnI-dam1_nnI)/dt/2;  vbbar_nnI = (dbbar_nnI-dbm1_nnI)/dt/2;
            aabar_nI = (fa0(NNnet.dof_nIA) - NNnet.caT_nI*lambda0 - NNnet.Da_nI_nnI*dabar_nnI - NNnet.Ka_nI_nnI*vabar_nnI)./NNnet.Manode_nI;
            abbar_nI = (fb0(NNnet.dof_nIB) - NNnet.cbT_nI*lambda0 - NNnet.Db_nI_nnI*dbbar_nnI - NNnet.Kb_nI_nnI*vbbar_nnI)./NNnet.Mbnode_nI;
            x = [dabar_nnI(NNnet.dof_nIA_nnIA), vabar_nnI(NNnet.dof_nIA_nnIA), aabar_nI; 
                 dbbar_nnI(NNnet.dof_nIB_nnIB), vbbar_nnI(NNnet.dof_nIB_nnIB), abbar_nI];
            % x = [da_nI, va_nI, aabar_nI; 
            %      db_nI, vb_nI, abbar_nI];
            [ahat] = (predict(NNnet.net,(x - NNnet.muX)./NNnet.sigmaX)*NNnet.sigmaL+NNnet.muL)*NNnet.max;
            ahat = double(ahat);
            aahat_nI = ahat(1:length(NNnet.dof_nIA)); abhat_nI = ahat(length(NNnet.dof_nIA)+1:end);

            % aahat_nI = aabar_nI; abhat_nI = abbar_nI;

            dahat_nI = 2*da_nI - dam1_nI + dt^2*aahat_nI; dbhat_nI = 2*db_nI - dbm1_nI + dt^2*abhat_nI;
            vahat_nI = (dahat_nI-da_nI)/dt;  vbhat_nI = (dbhat_nI-db_nI)/dt;

            fahat_I = fa(NNnet.dof_IA) - NNnet.Da_I_nI*vahat_nI - NNnet.Ka_I_nI*dahat_nI;
            fbhat_I = fb(NNnet.dof_IB) - NNnet.Db_I_nI*vbhat_nI - NNnet.Kb_I_nI*dbhat_nI;

            % Newmark parameters
            deltaA = 0.5; alphaA = 0.25; % TR
            deltaB = 0.5; alphaB = 0.25;
            a0a = deltaA*dt; a1a = alphaA*dt^2;
            a2a = (1-deltaA)*dt; a3a = dt; a4a = (0.5-alphaA)*dt^2;
            a0b = deltaB*dt; a1b = alphaB*dt^2;
            a2b = (1-deltaB)*dt; a3b = dt; a4b = (0.5-alphaB)*dt^2;
            
            Ma1 = NNnet.Manode_I + a0a*NNnet.Danode_I + a1a*NNnet.Kanode_I;
            Mb1 = NNnet.Mbnode_I + a0b*NNnet.Dbnode_I + a1b*NNnet.Kbnode_I;
            invMa1 = 1./Ma1; invMb1 = 1./Mb1;

            Yaa = invMa1.*diag(NNnet.caT_I); Yva = a0a*Yaa; Yda = a1a*Yaa;
            Yab = invMb1.*diag(NNnet.cbT_I); Yvb = a0b*Yab; Ydb = a1b*Yab;
            Hmat = diag(NNnet.cbT_I').*Yvb+diag(NNnet.caT_I').*Yva;

            b1a = fahat_I - NNnet.Danode_I.*(va_I + a2a*aa_I) - NNnet.Kanode_I.*(da_I+a3a*va_I+a4a*aa_I);
            aabar = invMa1.*b1a;
            vabar = va_I + a2a*aa_I + a0a*aabar;
            dabar = da_I + a3a*va_I + a4a*aa_I + a1a*aabar;

            b1b = fbhat_I - NNnet.Dbnode_I.*(vb_I + a2b*ab_I) - NNnet.Kbnode_I.*(db_I+a3b*vb_I+a4b*ab_I);
            abbar = invMb1.*b1b;
            vbbar = vb_I + a2b*ab_I + a0b*abbar;
            dbbar = db_I + a3b*vb_I + a4b*ab_I + a1b*abbar;

            Hrhs = diag(NNnet.caT_I').*vabar+diag(NNnet.cbT_I').*vbbar;

            lambda = Hrhs./Hmat;
        case 5
            aa0 = aa(NNnet.doffreeA); va0 = va(NNnet.doffreeA); da0 = da(NNnet.doffreeA);
            ab0 = ab(NNnet.doffreeB); vb0 = vb(NNnet.doffreeB); db0 = db(NNnet.doffreeB);
            vIa0 = va0(NNnet.dofInIA); dIa0 = da0(NNnet.dofInIA); vIb0 = vb0(NNnet.dofInIB); dIb0 = db0(NNnet.dofInIB);
            aIa0 = aa0(NNnet.dofInIA); aIb0 = ab0(NNnet.dofInIA);

            f1N = [fa(Set_load_A)', fb(Set_load_B)'];
            
            if size(f1N,2)
                x = [vIa0,dIa0,vIb0,dIb0,aIa0,aIb0,repmat(f1N,nI,1)];
            else
                x = [vIa0,dIa0,vIb0,dIb0,aIa0,aIb0];
            end
            for idof = 1:nI
                temp = predict(NNnet.net(idof),(x(idof,:)-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:));
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                lambda(idof,1) = temp*NNnet.max(idof);
            end
        case 6
            aa0 = aa(NNnet.doffreeA); va0 = va(NNnet.doffreeA); da0 = da(NNnet.doffreeA);
            ab0 = ab(NNnet.doffreeB); vb0 = vb(NNnet.doffreeB); db0 = db(NNnet.doffreeB);
            vIa0 = va0(NNnet.dofInIA); dIa0 = da0(NNnet.dofInIA); vIb0 = vb0(NNnet.dofInIB); dIb0 = db0(NNnet.dofInIB);
            aIa0 = aa0(NNnet.dofInIA); aIb0 = ab0(NNnet.dofInIA);

            f1N = [fa(Set_load_A)', fb(Set_load_B)'];
            
            if size(f1N,2)
                x = [vIa0,dIa0,vIb0,dIb0,aIa0,aIb0,lambda0,repmat(f1N,nI,1)];
            else
                x = [vIa0,dIa0,vIb0,dIb0,aIa0,aIb0,lambda0];
            end
            for idof = 1:nI
                temp = predict(NNnet.net(idof),(x(idof,:)-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:));
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                lambda(idof,1) = temp*NNnet.max(idof);
            end
        case 7
            f1N = [fa(Set_load_A)', fb(Set_load_B)'];
            
            if size(f1N,2)
                x = [va',da',vb',db',aa',ab',lambda0',f1N];
            else
                x = [va',da',vb',db',aa',ab',lambda0'];
            end
            lambda = (predict(NNnet.net,(x - NNnet.muX)./NNnet.sigmaX).*NNnet.sigmaL+NNnet.muL).*NNnet.max;
            lambda = lambda';
        case 14
            va0 = va(NNnet.doffreeA); da0 = da(NNnet.doffreeA);
            vb0 = vb(NNnet.doffreeB); db0 = db(NNnet.doffreeB);
            vIa0 = va0(NNnet.dofInIA); dIa0 = da0(NNnet.dofInIA); vIb0 = vb0(NNnet.dofInIB); dIb0 = db0(NNnet.dofInIB);
            finta0 = NNnet.Da*va0 + NNnet.Ka*da0; fintb0 = NNnet.Db*vb0 + NNnet.Kb*db0;
            fIa1 = fa(Idof_A); fIb1 = fb(Idof_B);                 
            fintIa0 = finta0(NNnet.dofInIA); fintIb0 = fintb0(NNnet.dofInIB);
            x = [vIa0,dIa0,vIb0,dIb0,fintIa0./MIanode,fintIb0./MIbnode,fIa1./MIanode,fIb1./MIbnode];
            for idof = 1:nI
                temp = predict(NNnet.net(idof),(x(idof,:)-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:))*MInode(idof);
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                lambda(idof,1) = temp*NNnet.max(idof);
            end
        case 15
            va1 = va(NNnet.doffreeA) + dt*aa(NNnet.doffreeA); da1 = da(NNnet.doffreeA) + dt*(va1+va(NNnet.doffreeA))/2;
            vb1 = vb(NNnet.doffreeB) + dt*ab(NNnet.doffreeB); db1 = db(NNnet.doffreeB) + dt*(vb1+vb(NNnet.doffreeB))/2;
            vIa1 = va1(NNnet.dofInIA); dIa1 = da1(NNnet.dofInIA); vIb1 = vb1(NNnet.dofInIB); dIb1 = db1(NNnet.dofInIB);
            finta1 = NNnet.Da*va1 + NNnet.Ka*da1; fintb1 = NNnet.Db*vb1 + NNnet.Kb*db1;
            fIa1 = fa(Idof_A); fIb1 = fb(Idof_B);                 
            fintIa1 = finta1(NNnet.dofInIA); fintIb1 = fintb1(NNnet.dofInIB);
            abarA = (fIa1-fintIa1)./MIanode;
            abarB = (fIb1-fintIb1)./MIbnode;
            x = [vIa1,dIa1,vIb1,dIb1,abarA,abarB,lambda0./MInode];
            for idof = 1:nI
                temp = predict(NNnet.net(idof),(x(idof,:)-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:));
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                temp = temp*NNnet.max(idof);
                lambda(idof,1) = (temp + caI(idof)*abarA(idof) + cbI(idof)*abarB(idof))*MInode(idof);
            end
        case 16
            aa0 = aa(NNnet.doffreeA); va0 = va(NNnet.doffreeA); da0 = da(NNnet.doffreeA);
            ab0 = ab(NNnet.doffreeB); vb0 = vb(NNnet.doffreeB); db0 = db(NNnet.doffreeB);
            switch 'centeral'
                case 'forward'
                    va1 = va0 + dt*aa0; da1 = da0 + dt*(va1+va0)/2;
                    vb1 = vb0 + dt*ab0; db1 = db0 + dt*(vb1+vb0)/2;
                case 'centeral'
                    vam1 = vam1(NNnet.doffreeA); dam1 = dam1(NNnet.doffreeA);
                    vbm1 = vbm1(NNnet.doffreeB); dbm1 = dbm1(NNnet.doffreeB);
                    va1 = vam1 + 2*dt*aa0; da1 = dam1 + 2*dt*va0;
                    vb1 = vbm1 + 2*dt*ab0; db1 = dbm1 + 2*dt*vb0;
            end
            aIa0 = aa0(NNnet.dofInIA); vIa0 = va0(NNnet.dofInIA); dIa0 = da0(NNnet.dofInIA); 
            aIb0 = ab0(NNnet.dofInIB); vIb0 = vb0(NNnet.dofInIB); dIb0 = db0(NNnet.dofInIB);
            vIa1 = va1(NNnet.dofInIA); dIa1 = da1(NNnet.dofInIA); vIb1 = vb1(NNnet.dofInIB); dIb1 = db1(NNnet.dofInIB);
            finta0 = NNnet.Da*va0 + NNnet.Ka*da0; fintb0 = NNnet.Db*vb0 + NNnet.Kb*db0;
            fintIa0 = finta0(NNnet.dofInIA); fintIb0 = fintb0(NNnet.dofInIB);
            finta1 = NNnet.Da*va1 + NNnet.Ka*da1; fintb1 = NNnet.Db*vb1 + NNnet.Kb*db1;
            fintIa1 = finta1(NNnet.dofInIA); fintIb1 = fintb1(NNnet.dofInIB);
            fIa1 = fa(Idof_A); fIb1 = fb(Idof_B);            
            x = [aIa0,vIa0,dIa0,aIb0,vIb0,dIb0,vIa1,dIa1,vIb1,dIb1,lambda0,fintIa0,fintIb0,fintIa1,fintIb1,fIa1,fIb1];
            x = [aIa0,vIa0,dIa0,aIb0,vIb0,dIb0,lambda0,fintIa0,fintIb0,fintIa1,fintIb1];
            for idof = 1:nI
                temp = predict(NNnet.net(idof),(x(idof,:)-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:));
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                lambda(idof,1) = temp*NNnet.max(idof);
            end
        
        case 17
            va1 = va(NNnet.doffreeA) + dt*aa(NNnet.doffreeA); da1 = da(NNnet.doffreeA) + dt*(va1+va(NNnet.doffreeA))/2;
            vb1 = vb(NNnet.doffreeB) + dt*ab(NNnet.doffreeB); db1 = db(NNnet.doffreeB) + dt*(vb1+vb(NNnet.doffreeB))/2;
            vIa1 = va1(NNnet.dofInIA); dIa1 = da1(NNnet.dofInIA); vIb1 = vb1(NNnet.dofInIB); dIb1 = db1(NNnet.dofInIB);
            finta1 = NNnet.Da*va1 + NNnet.Ka*da1; fintb1 = NNnet.Db*vb1 + NNnet.Kb*db1;
            fIa1 = fa(Idof_A); fIb1 = fb(Idof_B);                 
            fintIa1 = finta1(NNnet.dofInIA); fintIb1 = fintb1(NNnet.dofInIB);
            x = [vIa1,dIa1,vIb1,dIb1,(fIa1-fintIa1)./MIanode,(fIb1-fintIb1)./MIbnode];
            for idof = 1:nI/2
                temp = predict(NNnet.net(idof),([x(2*idof-1,:), x(2*idof,:)]-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:))*MInode(idof);
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                lambda(2*idof-1,1) = temp(1)*NNnet.max(idof);
                lambda(2*idof,1) = temp(2)*NNnet.max(idof);
            end
        
        case 18
            va0 = va(NNnet.doffreeA); da0 = da(NNnet.doffreeA);
            vb0 = vb(NNnet.doffreeB); db0 = db(NNnet.doffreeB);
            vIa0 = va0(NNnet.dofInIA); dIa0 = da0(NNnet.dofInIA); vIb0 = vb0(NNnet.dofInIB); dIb0 = db0(NNnet.dofInIB);
            finta0 = NNnet.Da*va0 + NNnet.Ka*da0; fintb0 = NNnet.Db*vb0 + NNnet.Kb*db0;
            fIa1 = fa(Idof_A); fIb1 = fb(Idof_B);                 
            fintIa0 = finta0(NNnet.dofInIA); fintIb0 = fintb0(NNnet.dofInIB);
            x = [vIa0,dIa0,vIb0,dIb0,fintIa0./MIanode,fintIb0./MIbnode,fIa1./MIanode,fIb1./MIbnode,lambda0./MInode];
            for idof = 1:nI
                temp = predict(NNnet.net(idof),(x(idof,:)-NNnet.muX(idof,:))./NNnet.sigmaX(idof,:))*MInode(idof);
                temp = temp.*NNnet.sigmaL(idof,:)+NNnet.muL(idof,:);
                lambda(idof,1) = temp*NNnet.max(idof);
            end

    end
end