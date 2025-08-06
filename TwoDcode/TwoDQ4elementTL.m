function [fintel, Del, Kel, fextel] = TwoDQ4elementTL(xy, xy_c, typ, E, nu, bxy, edgeloads)

% This subroutine calculates the "element" K and f vectors
% Input:
% ------
% xy : 4x2 matrix :      [ x1 y1;
%                          x2 y2;
%                          x3 y3;
%                          x4 y4 ]
% xy_c : 4x2 matrix :      [ x1c y1c;
%                          x2c y2c;
%                          x3c y3c;
%                          x4c y4c ]
% typ, rho, E, nu : Material properties
% bxy : 2x1 vector : [ bx;      CONSTANT "body force" for the element
%                      by ]
% edgeloads : ()x3 matrix :     CONSTANT "edge traction" on an edge
%             [ EdgeNumber, tnX, tnY;   (Upto 4 edges - or NO (ZERO) edges)
%               EdgeNumber, tnX, tnY;
%               EdgeNumber, tnX, tnY; ]
% ( Edge1:Node1-Node2, Edge2:Node2-Node3, Edge3:Node3-Node1 ... )

% Mel = zeros(8,8);
Del = zeros(8,8);
Kel = zeros(8,8);
fintel = zeros(8,1);
fextel = zeros(8,1);

% Construct Gauss point locations and weights in 2D for "n1d" points in 1-D
n1d = 2; % 2: Full integration    ;    1: Reduced integration
[xi1 wi] = Gauss1d(n1d); 
xi2 = xi1;                        % xi2 is the same as "eta"
[Xi Eta] = meshgrid(xi1,xi2);
[Wi Wj]  = meshgrid(wi,wi);
Wij = Wi.*Wj;
Xi  = reshape(Xi, 1, size(Xi,1)*size(Xi,2));
Eta = reshape(Eta,1, size(Eta,1)*size(Eta,2));
Wij = reshape(Wij,1, size(Wij,1)*size(Wij,2));

ngp = length(Wij); % Total number of Gauss Points

[Nhat, dNhatdxi, dNhatdeta] = TwoDQ4shape(Xi, Eta);

for ig = 1:ngp % gauss points over the domain of the element
    
    % Get the jacobian and the determinant at the current gauss point
    Jmat = zeros(2);
    Jmat_c = zeros(2);
    for inod = 1:4
        Jmat(1,1) = Jmat(1,1) + dNhatdxi(inod,ig)*xy(inod,1);
        Jmat(1,2) = Jmat(1,2) + dNhatdeta(inod,ig)*xy(inod,1);
        Jmat(2,1) = Jmat(2,1) + dNhatdxi(inod,ig)*xy(inod,2);
        Jmat(2,2) = Jmat(2,2) + dNhatdeta(inod,ig)*xy(inod,2);
        
        Jmat_c(1,1) = Jmat_c(1,1) + dNhatdxi(inod,ig)*xy_c(inod,1);
        Jmat_c(1,2) = Jmat_c(1,2) + dNhatdeta(inod,ig)*xy_c(inod,1);
        Jmat_c(2,1) = Jmat_c(2,1) + dNhatdxi(inod,ig)*xy_c(inod,2);
        Jmat_c(2,2) = Jmat_c(2,2) + dNhatdeta(inod,ig)*xy_c(inod,2);
    end
    
    detJ = det(Jmat);
    dNdxdy_c = (Jmat_c')\[ (dNhatdxi(:,ig))'; (dNhatdeta(:,ig))'];
    F = [Jmat_c/Jmat, [0;0]; 0,0,1]; % Deformation gradient
    
    % Kirchhoff stress & tangent stiffness
    if matches(typ,'Isotropic')
        [strKirchhoff, Cijkl] = Isotropic(E, nu, F);
    elseif matches(typ,'NeoHookean')
        [strKirchhoff, Cijkl] = NeoHookean(E, nu, F);
    end
    
    nelnodes = 4; % No. nodes on the element
    ndof = 2;     % No. degrees of freedom per node
    ncoord = 2;   % No. spatial coords (2 for 2D, 3 for 3D)
    
    for a = 1:nelnodes
        for i = 1:ndof
            row = ndof*(a-1)+i;
            for b = 1:nelnodes
                for k = 1:ndof
                    col = ndof*(b-1)+k;
                    for j = 1:ncoord
                        for l = 1:ncoord
                            Kel(row,col) = Kel(row,col) + Cijkl(i,j,k,l)*dNdxdy_c(j,a)*dNdxdy_c(l,b)*Wij(ig)*detJ;
                        end
                        Kel(row,col) = Kel(row,col) - ...
                               strKirchhoff(i,j)*dNdxdy_c(k,a)*dNdxdy_c(j,b)*Wij(ig)*detJ;

                    end
                end
            end            
            for j = 1 : ncoord 
                fintel(row) = fintel(row) + strKirchhoff(i,j)*dNdxdy_c(j,a)*Wij(ig)*detJ;
            end
        end
    end
    
    N_mat = zeros(2,8);
    for j = 1:4 % 4 nodes
        N_mat(1, 2*j-1) = Nhat(j,ig);
        N_mat(2, 2*j)   = Nhat(j,ig);
    end
    
    % Element Stiffness Matrix & Load Vector
%     Mel = Mel + Wij(ig)*N_mat'*rho*N_mat*detJ;
    fextel = fextel + Wij(ig)*N_mat'*bxy*detJ;
    
end % gauss points

% For edge loads
for iedge = 1:size(edgeloads,1)
    switch(edgeloads(iedge,1))
        case 1
            Xi  =  xi1;
            Eta = -ones(1,n1d);
        case 2
            Xi  =  ones(1,n1d);
            Eta =  xi2;
        case 3
            Xi  = -xi1;
            Eta =  ones(1,n1d);
        case 4
            Xi  =  ones(1,n1d);
            Eta = -xi2;
    end
    
    [Nhat, dNhatdxi, dNhatdeta] = TwoDQ4shape(Xi, Eta);
    
    for ig = 1:n1d % gauss points along each edge
    
        % Get the jacobian and the determinant at the current gauss point
        Jmat = zeros(2);
        for inod = 1:4
            Jmat(1,1) = Jmat(1,1) + dNhatdxi(inod,ig)*xy(inod,1);
            Jmat(1,2) = Jmat(1,2) + dNhatdeta(inod,ig)*xy(inod,1);
            Jmat(2,1) = Jmat(2,1) + dNhatdxi(inod,ig)*xy(inod,2);
            Jmat(2,2) = Jmat(2,2) + dNhatdeta(inod,ig)*xy(inod,2);
        end
        
        switch(edgeloads(iedge,1))
            case {1,3}
                Lfac = sqrt( (Jmat(1,1))^2 + (Jmat(2,1))^2 );
            case {2,4}
                Lfac = sqrt( (Jmat(1,2))^2 + (Jmat(2,2))^2 );
        end
        
        N_mat = zeros(2,8);
        for j = 1:4 % 4 nodes
            N_mat(1, 2*j-1) = Nhat(j,ig);
            N_mat(2, 2*j)   = Nhat(j,ig);
        end
    
        % Element Load Vector contribution
        fextel = fextel + wi(ig)*N_mat'*(edgeloads(iedge,2:3))'*Lfac;
    
    end % gauss points
    
end



