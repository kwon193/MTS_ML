function [ug_mode,ugdot_mode,ugddot_mode] = MDOF_exact(time_h,w,P,ug_ini,ugdot_ini,Avec,wpvec,Ptvec)
%%% Mode superposition (n) without damping

% [P,W] = eig(full(Kg),full(Mg));
% w = sqrt(diag(W));
time_h = time_h';

ug_mode = zeros(length(w),1);
ugdot_mode = zeros(length(w),1);
ugddot_mode = zeros(length(w),1);

for ind = 1:length(Ptvec)
    Pt = Ptvec(ind); wp = wpvec(ind); A = Avec(ind);

    R = A*P(Pt,:)';

    x_ini = P^(-1)*ug_ini;
    xdot_ini = P^(-1)*ugdot_ini;

    beta = x_ini; alpha = (xdot_ini - R.*(wp./w.^2)./(1-(wp./w).^2))./w;
    u = (R./w.^2)./(1-(wp./w).^2).*sin(wp*time_h) + alpha.*sin(w.*time_h) + beta.*cos(w.*time_h);
    udot = (R./w.^2)./(1-(wp./w).^2).*wp.*cos(wp.*time_h) + alpha.*w.*cos(w.*time_h) - beta.*w.*sin(w.*time_h);
    uddot = -(R./w.^2)./(1-(wp./w).^2)*wp^2.*sin(wp.*time_h) - alpha.*w.^2.*sin(w.*time_h) - beta.*w.^2.*cos(w.*time_h);

    ug_mode     = ug_mode     + P*u;
    ugdot_mode  = ugdot_mode  + P*udot;
    ugddot_mode = ugddot_mode + P*uddot;
end

ug_mode = ug_mode'; ugdot_mode = ugdot_mode'; ugddot_mode = ugddot_mode';