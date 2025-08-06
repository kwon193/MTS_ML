function [strKirchhoff, Cijkl] = NeoHookean(E, nu, F)
% Refer: https://solidmechanics.org/text/Chapter3_5/Chapter3_5.htm
% For Generalized Neo-Hookean solid
% Strain-energy density function:
%        Ubar = C10*(I1bar-3) + 1/D1*(J-1)^2
%        where C10=mu/2 and D1 = 2/K
% Input:
%        E: Elastic modulus
%        nu: Poisson's ratio
%        F: deformation gradient (=dx/dX, x: current, X: reference)
% Output:
%        strKirchhoff: Kirchhoff stress
%        Cijkl      : tangent stiffness

% Lame constants
lambda = E*nu/((1+nu)*(1-2*nu)); mu = E/(2*(1+nu));
% Bulk modulus
K = E/(3*(1-2*nu));

C10 = mu/2; D1 = 2/K; % Parameters for Neo-Hookean model

J = det(F);    % Jaociban: total volume change
B = F*F';      % left Cauchy-Green strain tensor
I1 = trace(B); % 1st strain invariant

% Stress measures
strCauchy   = 2*C10/J^(5/3)*(B - 1/3*I1*eye(3)) + 2/D1*(J-1)*eye(3); % Cauchy
strKirchhoff   = J*strCauchy; % Kirchhoff
% str2ndPiola = 2*C10/J^(2/3)*eye(3) - (2*C10/(3*J^(2/3))*I1 - 2/D1*(J^2-J))*inv(B'); % 2nd Piola-Kirchhoff

dl = eye(3); % Kronecker Delta
Cijkl = zeros(3,3,3,3); % tagent stiffness 
for i=1:3
    for j=1:3
        for k=1:3
            for l=1:3
                Cijkl(i,j,k,l) = 2*C10/J^(2/3)*(dl(i,k)*B(j,l)+B(i,l)*dl(j,k)-2/3*(B(i,j)*dl(k,l)+B(k,l)*dl(i,j))+2/3*I1/3*dl(i,j)*dl(k,l)) ...
                             + 2/D1*(2*J-1)*J*dl(i,j)*dl(k,l);
            end
        end
    end
end

end
