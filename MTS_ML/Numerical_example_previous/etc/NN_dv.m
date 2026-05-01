function [d,v] = NN_dv(NNnet,da,va,aa,db,vb,ab,lambda0,fa,fb,...
                        dt,MIanode,MIbnode,MInode,caI,cbI,Idof_A,Idof_B,nI, ...
                        dam1,vam1,aam1,dbm1,vbm1,abm1)
if nargin < 20; dam1 = da; vam1 = va; aam1 = aa; dbm1 = db; vbm1 = vb; abm1 = ab; end
    switch NNnet.DataSet_opt
        case 1
            ud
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
        case 1.5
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
        case 2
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
        case 3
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
        case 6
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
        case 6.02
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
        case 7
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
        case 8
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