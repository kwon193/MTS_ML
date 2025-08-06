function [Mel, Kel, fel] = TwoDB3FPelement(xy, E, I, A, bxy, rho, alpha, mu)

% This subroutine calculates the "element" K and f vectors
% Bar element + Bernoulli-Euler beam element (fixed-pinned BCs)
% Input:
% ------
% xy : 2x2 matrix :      [ x1 y1;
%                          x2 y2]
% E, I, A, rho: Material properties given (elastic modulus, second moment of inertia, cross-section area, density
% bxy : 3x1 vector : [ bx;      CONSTANT "body force" for the element (m': derivative of moment per length)
%                      by;
%                      m']

if nargin < 7; alpha = 0; end
if nargin < 8; mu = 0; end

% mu = 1; % 0: consistent / 1: lumped
% alpha = 0.5e-6/210; % typically 0 ~ 1/50
% alpha = 1/78; % HRZ

dx = xy(2,1)-xy(1,1); dy = xy(2,2)-xy(1,2);

L = sqrt(dx^2+dy^2); % length of frame
costh = dx/L; sinth = dy/L;
T = [costh, -sinth; % rotational matrix
     sinth, costh];
T3 = blkdiag(T,1,T,1);
	 
buw = T'*bxy(1:2);
n = buw(1); q = buw(2);
diffm = bxy(3);

Mel = zeros(8,8);
Kel = zeros(8,8);
fel = zeros(8,1);

Kel_bar = E*A/L*[1, -1;
                 -1, 1];
Mel_C_bar = rho*A*L/6*[2, 1;
                       1, 2];
Mel_L_bar = rho*A*L/2*[1, 0;
                       0, 1];

Kel_beam = E*I/L^3*[3, 3*L, -3, 0;
					3*L, 3*L^2, -3*L, 0;
					-3, -3*L, 3, 0;
					0, 0, 0, 0];
Mel_C_beam = rho*A*L/420*[204, 36*L, 117/2, 0;
                         36*L, 8*L^2, 33*L/2, 0;
						 117/2, 33*L/2, 99, 0;
						 0, 0, 0, 0];
Mel_L_beam = rho*A*L*[0.5, 0, 0, 0;
                     0, alpha*L^2, 0, 0;
					 0, 0, 0.5, 0;
					 0, 0, 0, alpha*L^2];
Kel = blkdiag(Kel_bar, Kel_beam); % (u1, u2, w1, theta1, w2, theta2)
Mel_C = blkdiag(Mel_C_bar, Mel_C_beam);
Mel_L = blkdiag(Mel_L_bar, Mel_L_beam);

order = [1, 3, 4, 2, 5, 6];
Kel = Kel(order,order); % (u1, w1, theta1, u1, u2, theta2)
Mel_C = Mel_C(order,order);
Mel_L = Mel_L(order,order);
Mel = (1-mu)*Mel_C + mu*Mel_L;

Kel = T3*Kel*T3';
Mel = T3*Mel*T3';

fel = [n*L/2;
       n*L/2;
	   (q-diffm)*L/8*5;
	   (q-diffm)*L^2/8;
	   (q-diffm)*L/8*3;
	   0];