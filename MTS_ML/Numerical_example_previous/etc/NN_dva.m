function [dI,vI,aIa,aIb] = NN_dva(NNnet,da,va,aa,db,vb,ab,lambda0,fa,fb,...
                            dt,MIanode,MIbnode,MInode,caI,cbI,Idof_A,Idof_B,nI, ...
                            dam1,vam1,aam1,dbm1,vbm1,abm1,fa0,fb0,Set_load_A,Set_load_B)
if nargin < 20; dam1 = da; vam1 = va; aam1 = aa; dbm1 = db; vbm1 = vb; abm1 = ab; fa0 = fa; fb0 = fb; Set_load_A = NaN; Set_load_B = NaN; end
    switch NNnet.DataSet_opt
        case 10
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
                dI(idof,1) = temp(1)*NNnet.max(idof);
                vI(idof,1) = temp(2)*NNnet.max(idof);
                aIa(idof,1) = temp(3)*NNnet.max(idof);
                aIb(idof,1) = temp(4)*NNnet.max(idof);
            end      
        case 11
            f1N = [fa(Set_load_A)', fb(Set_load_B)'];
            
            if size(f1N,2)
                x = [va',da',vb',db',aa',ab',lambda0',f1N];
            else
                x = [va',da',vb',db',aa',ab',lambda0'];
            end
            temp = (predict(NNnet.net,(x - NNnet.muX)./NNnet.sigmaX).*NNnet.sigmaL+NNnet.muL).*NNnet.max;
            dI = temp(1:nI); vI = temp(nI+1:2*nI); aIa = temp(2*nI+1:3*nI); aIb = temp(3*nI+1:4*nI);
        case 12
            f1N = [fa(Set_load_A)', fb(Set_load_B)'];

            
            if size(f1N,2)
                x = [va',da',vb',db',aa',ab',lambda0',f1N];
            else
                x = [va',da',vb',db',aa',ab',lambda0'];
            end
            temp = (predict(NNnet.net,(x - NNnet.muX)./NNnet.sigmaX).*NNnet.sigmaL+NNnet.muL).*NNnet.max;
            dI = temp(1:nI); vI = temp(nI+1:2*nI); aIa = temp(2*nI+1:3*nI); aIb = temp(3*nI+1:4*nI);
    end
end