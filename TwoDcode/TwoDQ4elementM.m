function [Mel] = TwoDQ4elementM(xy, rho, M_chos)

% This subroutine calculates the "element" M
% Input:
% ------
% xy : 4x2 matrix :      [ x1 y1;
%                          x2 y2;
%                          x3 y3;
%                          x4 y4 ]
% rho : density
% M_chos: 0 - lumped mass / 1 - consistent mass (default)
if nargin < 3; M_chos = 1; end

Mel = zeros(8,8);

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
    for inod = 1:4
        Jmat(1,1) = Jmat(1,1) + dNhatdxi(inod,ig)*xy(inod,1);
        Jmat(1,2) = Jmat(1,2) + dNhatdeta(inod,ig)*xy(inod,1);
        Jmat(2,1) = Jmat(2,1) + dNhatdxi(inod,ig)*xy(inod,2);
        Jmat(2,2) = Jmat(2,2) + dNhatdeta(inod,ig)*xy(inod,2);
    end

    detJ = det(Jmat);
	
    N_mat = zeros(2,8);
    for j = 1:4 % 4 nodes        
        N_mat(1, 2*j-1) = Nhat(j,ig);
        N_mat(2, 2*j)   = Nhat(j,ig);
    end
    
    % Element Mass Matrix
    Mel = Mel + Wij(ig)*N_mat'*rho*N_mat*detJ;
    
end % gauss points
Mel = (1-M_chos)*diag(sum(Mel)) + M_chos*Mel;