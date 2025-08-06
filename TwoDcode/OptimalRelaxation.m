function [omega] = OptimalRelaxation(A)
% Optimal relaxation paramter for Successive overrelaxation
D = diag(diag(A)); 
Cw = speye(size(A)) - D\A;
rho = abs(eigs(Cw,1));
mu = sqrt(rho);
omega = 1 + (mu/(1+sqrt(1-mu^2)))^2;
if omega < 0; warning('optimal omega is smaller than 0'); end
if omega > 2; warning('optimal omega is larger than 2'); end