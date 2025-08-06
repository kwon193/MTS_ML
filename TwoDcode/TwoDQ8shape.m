function [Nhat, dNhatdxi, dNhatdeta] = TwoDQ8shape(xi, eta)

% Input:
% xi  : [ - - - - - - - - - ]: array of some ("n") xi-locations
% eta : [ - - - - - - - - - ]: array of some ("n") eta-locations

% Output:
% Nhat      : 4x(n) matrix of shape functions
%             [ - - - - - - - - - ;           N1
%               - - - - - - - - - ;           N2
%               - - - - - - - - - ;           N3
%               - - - - - - - - -  ]          N4

% dNhatdxi  :4x(n) matrix of shape functions derivatives wrt "xi"
%             [ - - - - - - - - - ;           dN1dxi
%               - - - - - - - - - ;           dN2dxi
%               - - - - - - - - - ;           dN3dxi
%               - - - - - - - - -  ]          dN4dxi

% dNhatdeta :4x(n) matrix of shape functions derivatives wrt "eta"
%             [ - - - - - - - - - ;           dN1deta
%               - - - - - - - - - ;           dN2deta
%               - - - - - - - - - ;           dN3deta
%               - - - - - - - - -  ]          dN4deta


% xiI  = [ -1,  1,  1,  -1]; % Corner node locations
% etaI = [ -1, -1,  1,   1]; 
% 
% sizeN = [8 length(xi)]; % 8 Nodes
% 
% Nhat      = zeros(sizeN);
% dNhatdxi  = zeros(sizeN);
% dNhatdeta = zeros(sizeN);

% Shape Function
Nhat(1,:) = -1/4* (1-xi) .* (1-eta) .* (1+xi+eta);
Nhat(2,:) = -1/4* (1+xi) .* (1-eta) .* (1-xi+eta);
Nhat(3,:) = -1/4* (1+xi) .* (1+eta) .* (1-xi-eta);
Nhat(4,:) = -1/4* (1-xi) .* (1+eta) .* (1+xi-eta);
Nhat(5,:) =  1/2* (1 - xi.*xi) .* (1-eta);
Nhat(6,:) =  1/2* (1 + xi)   .* (1-eta.*eta);
Nhat(7,:) =  1/2* (1 - xi.*xi) .* (1 + eta);
Nhat(8,:) =  1/2* (1 - xi)   .* (1-eta.*eta);

% dNhatdxi
dNhatdxi(1,:) = -1/4* (-1+eta) .* (2*xi+eta);
dNhatdxi(2,:) =  1/4* (-1+eta) .* (-2*xi+eta);
dNhatdxi(3,:) =  1/4* (1+eta)  .* (2*xi+eta);
dNhatdxi(4,:) = -1/4* (1+eta)  .* (-2*xi+eta);
dNhatdxi(5,:) =  xi .* (-1+eta);
dNhatdxi(6,:) =  1/2* (1-eta.*eta);
dNhatdxi(7,:) =  -xi .* (1+eta);
dNhatdxi(8,:) =  1/2* (eta.*eta-1);

% dNhatdeta
dNhatdeta(1,:) = -1/4* (-1+xi)  .* (xi+2*eta);
dNhatdeta(2,:) =  1/4* ( 1+xi)  .* (-xi+2*eta);
dNhatdeta(3,:) =  1/4* ( 1+xi)  .* ( xi+2*eta);
dNhatdeta(4,:) = -1/4* (-1+xi)  .* (-xi+2*eta);
dNhatdeta(5,:) =  1/2* (xi.*xi-1);
dNhatdeta(6,:) =  -eta .* (1+xi);
dNhatdeta(7,:) =  1/2* (1-xi.*xi);
dNhatdeta(8,:) =  eta .* (xi-1);