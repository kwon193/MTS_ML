function [Mel, Kel, fel] = TwoDBTelement(xy, E, I, A, bxy, rho, G, As, mu, MK_Opt)

% This subroutine calculates the "element" K and f vectors
% Bar element + Timoshenko beam element
% Input:
% ------
% xy : 2x2 matrix :      [ x1 y1;
%                          x2 y2]
% E, I, A, rho, G, As: Material properties given (elastic modulus, second moment of inertia, cross-section area, density, shear modulus, effective shear area)
% bxy : 3x1 vector : [ bx;      CONSTANT "body force" for the element (m': derivative of moment per length)
%                      by;
%                      m]

if nargin < 9; mu = 1; end
if nargin < 10; MK_Opt = 2; end
% mu = 1; % 0: consistent / 1: lumped
% MK_Opt = 2; % 1: linear shape function for both / 2: Theory

dx = xy(2,1)-xy(1,1); dy = xy(2,2)-xy(1,2);

L = sqrt(dx^2+dy^2); % length of frame
costh = dx/L; sinth = dy/L;
T = [costh, -sinth; % rotational matrix
     sinth, costh];
T3 = blkdiag(T,1,T,1);
	 
buw = T'*bxy(1:2);
n = buw(1); q = buw(2);
m = bxy(3);

Mel = zeros(8,8);
Kel = zeros(8,8);
fel = zeros(8,1);

Kel_bar = E*A/L*[1, -1;
                 -1, 1];
Mel_C_bar = rho*A*L/6*[2, 1;
                       1, 2];
Mel_L_bar = rho*A*L/2*[1, 0;
                       0, 1];

switch MK_Opt % 1: linear shape function for both / 2: Theory
    case 1
        alpha = 6*E*I/G/A;
        Kel_beam = G*A/6/L*[6, 3*L, -6, 3*L;
					        3*L, 2*L^2+alpha, -3*L, L^2-alpha;
					        -6, -3*L, 6, -3*L;
					        3*L, L^2-alpha, -3*L, 2*L^2+alpha];
        Mel_C_beam = rho*L/6*[2*A, 0, A, 0;
                              0, 2*I, 0, I;
						      A, 0, 2*A, 0;
						      0, I, 0, 2*I];        
    case 2
        Phi = 12*E*I/(G*As*L^2);
        Kel_beam = E*I/(L^3*(1+Phi))*[12, 6*L, -12, 6*L;
				                    6*L, L^2*(4+Phi), -6*L, L^2*(2-Phi);
					                -12, -6*L, 12, -6*L;
					                6*L, L^2*(2-Phi), -6*L, L^2*(4+Phi)];
        Mel_CT = zeros(4,4);        
        Mel_CT(1,1) = 13/35 + 7/10*Phi + 1/3*Phi^2;
        Mel_CT(1,2) = (11/210 + 11/120*Phi + 1/24*Phi^2)*L;
        Mel_CT(1,3) = 9/70 + 3/10*Phi + 1/6*Phi^2;
        Mel_CT(1,4) = -(13/420 + 3/40*Phi + 1/24*Phi^2)*L;
        Mel_CT(2,2) = (1/105 + 1/60*Phi + 1/120*Phi^2)*L^2;
        Mel_CT(2,3) = (13/420 + 3/40*Phi + 1/24*Phi^2)*L;
        Mel_CT(2,4) = -(1/140 + 1/60*Phi + 1/120*Phi^2)*L^2;
        Mel_CT(3,3) = 13/35 + 7/10*Phi + 1/3*Phi^2;
        Mel_CT(3,4) = (11/210 + 11/120*Phi + 1/24*Phi^2)*L;
        Mel_CT(4,4) = (1/105 + 1/60*Phi + 1/120*Phi^2)*L^2;
        Mel_CT = rho*A*L/(1+Phi)^2 * Mel_CT;

        Mel_CR = zeros(4,4);        
        Mel_CR(1,1) = 6/5;
        Mel_CR(1,2) = (1/10 - 1/2*Phi)*L;
        Mel_CR(1,3) = -6/5;
        Mel_CR(1,4) = (1/10 - 1/2*Phi)*L;
        Mel_CR(2,2) = (2/15 + 1/6*Phi + 1/3*Phi^2)*L^2;
        Mel_CR(2,3) = (-1/10 + 1/2*Phi)*L;
        Mel_CR(2,4) = -(1/30 + 1/6*Phi - 1/6*Phi^2)*L^2;
        Mel_CR(3,3) = 6/5;
        Mel_CR(3,4) = (-1/10 + 1/2*Phi)*L;
        Mel_CR(4,4) = (2/15 + 1/6*Phi + 1/3*Phi^2)*L^2;
        Mel_CR = rho*I/(1+Phi)^2/L * Mel_CR;

        Mel_C_beam = Mel_CT + Mel_CR;
        Mel_C_beam(2,1) = Mel_C_beam(1,2);
        Mel_C_beam(3,1) = Mel_C_beam(1,3);
        Mel_C_beam(4,1) = Mel_C_beam(1,4);
        Mel_C_beam(3,2) = Mel_C_beam(2,3);
        Mel_C_beam(4,2) = Mel_C_beam(2,4);
        Mel_C_beam(4,3) = Mel_C_beam(3,4);
end
Mel_L_beam = rho*L/2*[A, 0, 0, 0;
                     0, I, 0, 0;
			         0, 0, A, 0;
			         0, 0, 0, I];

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
       q*L/2;
       m*L/2;
       n*L/2;
	   q*L/2;
       m*L/2];