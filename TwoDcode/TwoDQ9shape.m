function [Nhat, dNhatdxi, dNhatdeta] = TwoDQ9shape(xi, eta)

% Input:
% xi  : [ - - - - - - - - - ]: array of some ("n") xi-locations
% eta : [ - - - - - - - - - ]: array of some ("n") eta-locations

% Output:
% Nhat      : 9x(n) matrix of shape functions
%             [ - - - - - - - - - ;           N1
%               - - - - - - - - - ;           N2
%               - - - - - - - - - ;           N3 ...
%               - - - - - - - - -  ]          N9

% dNhatdxi  :9x(n) matrix of shape functions derivatives wrt "xi"
%             [ - - - - - - - - - ;           dN1dxi
%               - - - - - - - - - ;           dN2dxi
%               - - - - - - - - - ;           dN3dxi ...
%               - - - - - - - - -  ]          dN9dxi

% dNhatdeta :9x(n) matrix of shape functions derivatives wrt "eta"
%             [ - - - - - - - - - ;           dN1deta
%               - - - - - - - - - ;           dN2deta
%               - - - - - - - - - ;           dN3deta ...
%               - - - - - - - - -  ]          dN9deta


% xiI  = [ -1,  1,  1,  -1]; % Corner node locations
% etaI = [ -1, -1,  1,   1]; 
% 
sizeN = [9 length(xi)]; % 9 Nodes
% 
Nhat      = zeros(sizeN);
dNhatdxi  = zeros(sizeN);
dNhatdeta = zeros(sizeN);

% Shape Function
Nhat(1,:) = 1/2.*xi.*(xi-1) .* 1/2.*eta.*(eta-1);
Nhat(5,:) = -(xi.^2-1) .* 1/2.*eta.*(eta-1);
Nhat(2,:) = 1/2.*xi.*(xi+1) .* 1/2.*eta.*(eta-1);
Nhat(8,:) = 1/2.*xi.*(xi-1) .* -(eta.^2-1);
Nhat(9,:) = -(xi.^2-1) .* -(eta.^2-1);
Nhat(6,:) = 1/2.*xi.*(xi+1) .* -(eta.^2-1);
Nhat(4,:) = 1/2.*xi.*(xi-1) .* 1/2.*eta.*(eta+1);
Nhat(7,:) = -(xi.^2-1) .* 1/2.*eta.*(eta+1);
Nhat(3,:) = 1/2.*xi.*(xi+1) .* 1/2.*eta.*(eta+1);

% dNhatdxi
dNhatdxi(1,:) = 1/2.*(2*xi-1) .* 1/2.*eta.*(eta-1);
dNhatdxi(5,:) = -(2*xi) .* 1/2.*eta.*(eta-1);
dNhatdxi(2,:) = 1/2.*(2*xi+1) .* 1/2.*eta.*(eta-1);
dNhatdxi(8,:) = 1/2.*(2*xi-1) .* -(eta.^2-1);
dNhatdxi(9,:) = -(2*xi) .* -(eta.^2-1);
dNhatdxi(6,:) = 1/2.*(2*xi+1) .* -(eta.^2-1);
dNhatdxi(4,:) = 1/2.*(2*xi-1) .* 1/2.*eta.*(eta+1);
dNhatdxi(7,:) = -(2*xi) .* 1/2.*eta.*(eta+1);
dNhatdxi(3,:) = 1/2.*(2*xi+1) .* 1/2.*eta.*(eta+1);

% dNhatdeta
dNhatdeta(1,:) = 1/2.*xi.*(xi-1) .* 1/2.*(2*eta-1);
dNhatdeta(5,:) = -(xi.^2-1) .* 1/2.*(2*eta-1);
dNhatdeta(2,:) = 1/2.*xi.*(xi+1) .* 1/2.*(2*eta-1);
dNhatdeta(8,:) = 1/2.*xi.*(xi-1) .* -(2*eta);
dNhatdeta(9,:) = -(xi.^2-1) .* -(2*eta);
dNhatdeta(6,:) = 1/2.*xi.*(xi+1) .* -(2*eta);
dNhatdeta(4,:) = 1/2.*xi.*(xi-1) .* 1/2.*(2*eta+1);
dNhatdeta(7,:) = -(xi.^2-1) .* 1/2.*(2*eta+1);
dNhatdeta(3,:) = 1/2.*xi.*(xi+1) .* 1/2.*(2*eta+1);
