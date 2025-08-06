function [fintel, Del, Kel, fextel] = TwoDT3elementTL(xy, xy_c, typ, E, nu, bxy, edgeloads)

% This subroutine calculates the "element" K and f vectors 
% Input:
% ------
% xy : 3x2 matrix : [ x1 y1;
%                          x2 y2;
%                          x3 y3 ]
% xy_c : 3x2 matrix : [ x1c y1c;
%                          x2c y2c;
%                          x3c y3c ]
% typ, rho, E, nu : Material properties
% bxy : 2x1 vector : [ bx;      CONSTANT "body force" for the element
%                      by ]
% edgeloads : ()x3 matrix :     CONSTANT "edge traction" on an edge
%             [ EdgeNumber, tnX, tnY;   (Upto 3 edges - or NO (ZERO) edges)
%               EdgeNumber, tnX, tnY; 
%               EdgeNumber, tnX, tnY; ] 
% ( Edge1:Node1-Node2, Edge2:Node2-Node3, Edge3:Node3-Node1 )

% Mel = zeros(6,6);
Del = zeros(6,6);
Kel = zeros(6,6);
fintel = zeros(6,1);
fextel = zeros(6,1);

% Construct Gauss point locations and weights in 2D for "n2d" points in 2-D
n2d = 3; % 1 / 3
[Xi, Eta, Wij] = Gauss2dT3(n2d); 

ngp = length(Wij); % Total number of Gauss Points

[Nhat, dNhatdxi, dNhatdeta] = TwoDT3shape(Xi, Eta);

for ig = 1:ngp % gauss points over the domain of the element
    
    % Get the jacobian and the determinant at the current gauss point
    Jmat = zeros(2);
    Jmat_c = zeros(2);
    for inod = 1:3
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
    
    nelnodes = 3; % No. nodes on the element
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
    
    N_mat = zeros(2,6);
    for j = 1:3 % 3 nodes
        N_mat(1, 2*j-1) = Nhat(j,ig);
        N_mat(2, 2*j)   = Nhat(j,ig);
    end
    
    % Element Stiffness Matrix & Load Vector
%     Mel = Mel + Wij(ig)*N_mat'*rho*N_mat*detJ;
    fextel = fextel + Wij(ig)*N_mat'*bxy*detJ;
    
end % gauss points

numedgeloads = size(edgeloads,1);
for ii = 1:numedgeloads
    edgenum = edgeloads(ii,1);
    txy = edgeloads(ii,2:3)';
    edgenode1 = edgenum;
    edgenode2 = mod(edgenum,3)+1; % Edge1:1-2, Edge2:2-3, Edge3:3-1
    edgedofs = [2*edgenode1-1 2*edgenode1 2*edgenode2-1 2*edgenode2];
    edgelength = sqrt( (xy(edgenode2,1)-xy(edgenode1,1))^2 ...
                    +  (xy(edgenode2,2)-xy(edgenode1,2))^2 );
    fextel(edgedofs) = fextel(edgedofs) + edgelength/2*[ txy ; txy ];
end

