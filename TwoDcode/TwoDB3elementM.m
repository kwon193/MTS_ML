function [Mel] = TwoDB3elementM(xy, A, rho, alpha, mu)

% This subroutine calculates the "element" K and f vectors
% Bar element + Bernoulli-Euler beam element
% Input:
% ------
% xy : 2x2 matrix :      [ x1 y1;
%                          x2 y2]
% A, rho: Material properties given (cross-section area, density)

if nargin < 4; alpha = 0; end
if nargin < 5; mu = 0; end


% mu = 0; % 0: consistent / 1: lumped
% alpha = 0.5e-6/210; % typically 0 ~ 1/50
% alpha = 0;
% alpha = 1/78; % HRZ

dx = xy(2,1)-xy(1,1); dy = xy(2,2)-xy(1,2);

L = sqrt(dx^2+dy^2); % length of frame
costh = dx/L; sinth = dy/L;
T = [costh, -sinth; % rotational matrix
     sinth, costh];
T3 = blkdiag(T,1,T,1);	 

Mel_C_bar = rho*A*L/6*[2, 1;
                       1, 2];
Mel_L_bar = rho*A*L/2*[1, 0;
                       0, 1];
Mel_C_beam = rho*A*L/420*[156, 22*L, 54, -13*L;
                         22*L, 4*L^2, 13*L, -3*L^2;
						 54, 13*L, 156, -22*L;
						 -13*L, -3*L^2, -22*L, 4*L^2];
Mel_L_beam = rho*A*L*[0.5, 0, 0, 0;
                     0, alpha*L^2, 0, 0;
					 0, 0, 0.5, 0;
					 0, 0, 0, alpha*L^2];
Mel_C = blkdiag(Mel_C_bar, Mel_C_beam);
Mel_L = blkdiag(Mel_L_bar, Mel_L_beam);

order = [1, 3, 4, 2, 5, 6];
Mel_C = Mel_C(order,order);
Mel_L = Mel_L(order,order);
Mel = (1-mu)*Mel_C + mu*Mel_L;

Mel = T3*Mel*T3';