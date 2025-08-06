function [strs, strsV] = TwoDQ4elempostTL(xy, xy_c, typ, E, nu)

% This subroutine calculates the "element" stresses
% Input:
% ------
% xy      : 8x2 matrix :      [x1 y1;
%                               x2 y2;
%                               x3 y3;
%                               x4 y4]
% xy_c    : 8x2 matrix :      [x1c y1c;
%                               x2c y2c;
%                               x3c y3c;
%                               x4c y4c]
% typ, rho, E, nu : Material properties

% Construct Gauss point locations and weights in 3D for "n1d" points in 1-D
n1d = 2;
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

strs = []; strsV = [];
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
    
    F = [Jmat_c/Jmat, [0;0]; 0,0,1]; % Deformation gradient
    
    % Kirchhoff stress & tangent stiffness
    if matches(typ,'Isotropic')
        [strKirchhoff] = Isotropic(E, nu, F);
    elseif matches(typ,'NeoHookean')
        [strKirchhoff] = NeoHookean(E, nu, F);        
    end
    strKirchhoffVoigt = [strKirchhoff(1,1); strKirchhoff(2,2); strKirchhoff(1,2)];
    strKirchhoffVon = 0;
    for i = 1:3; for j = 1:3; strKirchhoffVon = strKirchhoffVon + strKirchhoff(i,j)*strKirchhoff(i,j); end; end
    strKirchhoffVon = sqrt(1.5*strKirchhoffVon);
                    
    strs = [strs  strKirchhoffVoigt/det(F)]; % Cauchy stress        
    strsV= [strsV strKirchhoffVon/det(F)];   % Von Mises stress
    
end % gauss points

if n1d==1
    strs = [strs  strs  strs  strs]; % Assuming the same stress at the 4 nodes
    strsV= [strsV strsV strsV strsV];
elseif n1d==2
    strs  = [strs(:,[1,3,4,2])];
    strsV = [strsV(:,[1,3,4,2])];
end

strs = strs'; % 4x3 (nodes x s11-s22-s12) components
strsV= strsV';


