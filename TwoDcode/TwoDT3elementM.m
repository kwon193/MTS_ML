function [Mel] = TwoDT3elementM(nodexyz, rho, M_chos)

% This subroutine calculates the "element" M
% Input:
% ------
% nodexyz : 3x2 matrix : [ x1 y1;
%                          x2 y2;
%                          x3 y3 ]
% rho : density
% M_chos: 0 - lumped mass / 1 - consistent mass (default)
if nargin < 3; M_chos = 1; end

Area = 1/2*det([1 1 1 ; nodexyz']);
% AbsArea = Area;
AbsArea = abs(Area);
     
Mel = rho*AbsArea/12* ...
    [2     0     1     0     1     0;
     0     2     0     1     0     1;
     1     0     2     0     1     0;
     0     1     0     2     0     1;
     1     0     1     0     2     0;
     0     1     0     1     0     2];
Mel = (1-M_chos)*diag(sum(Mel)) + M_chos*Mel;