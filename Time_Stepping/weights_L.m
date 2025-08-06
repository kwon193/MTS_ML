function [W,w] = weights_L(Ltype, gI, pI, m, p, g, alphaf)
%%% Weight functions for interpolation of Lagrange multiplier
%%% INPUT:
%   Ltype: Polynomial, Bezier, Constant, Piecewise_Linear,
%   Polynomial_plus_Constant, Piecewise_Cubic, makima, cubic, nearest,
%   Constant_plus_Polynomial
%   gI: gamma_i, spliting ratio for Lagrange multiplier
%   pI: number of unknown Lagrange multiplier
%   m: time-step ratio
%   p: number of stage
%   g: gamma, splitting ratio for states
%   alphaf: alpha paramter for force or Lagmultiplier (e.g. f_{n+i+alphaf} = (1-alphaf)*f_{n+i} + alphaf*f_{n+i+1}
%%% OUTPUT:
%   W, w: weight functions
switch Ltype
    case 'Polynomial' % Default
        L_interp_type = 0;
    case 'Bezier'
        L_interp_type = 1;
    case 'Constant'
        L_interp_type = 2;
    case 'Piecewise_Linear'
        L_interp_type = 3;
        if ~issorted(gI,'ascend'); warning('gI should be in ascending order'); end
        if iscolumn(gI); gIw0 = [0; gI]; else; gIw0 = [0, gI]; end
    case 'Polynomial_plus_Constant'
        L_interp_type = 4;
    case 'Piecewise_Cubic'
        L_interp_type = 5;
        if ~issorted(gI,'ascend'); warning('gI should be in ascending order'); end
        if iscolumn(gI); gIw0 = [0; gI]; else; gIw0 = [0, gI]; end
    case {'makima','cubic', 'nearest'}
        L_interp_type = 6;
        if iscolumn(gI); gIw0 = [0; gI]; else; gIw0 = [0, gI]; end
    case 'Constant_plus_Polynomial'
        L_interp_type = 7;
end

W = zeros(p,pI,m);
w = zeros(p,m);
for jnd = 1:p
    for lnd = 1:m
        if isscalar(alphaf)
            if jnd == 1
                k = lnd - 1 + alphaf*g(jnd);
            else
                k = lnd - 1 + (1-alphaf)*g(jnd-1) + alphaf*g(jnd);
            end
        else
            if jnd == 1
                k = lnd - 1 + alphaf(jnd)*g(jnd);
            else
                k = lnd - 1 + (1-alphaf(jnd))*g(jnd-1) + alphaf(jnd)*g(jnd);
            end
        end
        for knd = 1:pI
            if L_interp_type == 0 % Polynomial
                tempvalue = k/gI(knd)/m;
                for ind = 1:pI
                    if knd ~= ind
                        tempvalue = tempvalue*(k-gI(ind)*m)/(gI(knd)-gI(ind))/m;
                    end
                end
            elseif L_interp_type == 1 % Bezier
                % n = pI; i = knd; t = k/m;
                tempvalue = nchoosek(pI,knd)*(k/m)^knd*(1-(k/m))^(pI-knd);
            elseif L_interp_type == 2 % Constant
                % tempvalue = 1/(m*p+1);
                if knd == pI
                    tempvalue = 1;
                else
                    tempvalue = 0;
                end
            elseif L_interp_type == 3 % Piecewise_Linear
                ind = 1;
                % while k >= gIw0(ind)*m
                %     ind = ind + 1;
                %     if ind+1 > length(gIw0); ind = ind - 1; break; end
                %     if k < gIw0(ind+1)*m; break; end
                % end
                % if ind == knd+1
                %     tempvalue = (k-gIw0(ind+1)*m)/(gIw0(ind)-gIw0(ind+1))/m; 
                % elseif ind+1 == knd+1
                %     tempvalue = (k-gIw0(ind)*m)/(gIw0(ind+1)-gIw0(ind))/m; 
                % else
                %     tempvalue = 0;
                % end
                while k >= gIw0(ind)*m
                    ind = ind + 1;
                    if ind+1 > length(gIw0); break; end
                    if k < gIw0(ind)*m; break; end
                end
                if ind == knd+1
                    tempvalue = (k-gIw0(ind-1)*m)/(gIw0(ind)-gIw0(ind-1))/m; 
                elseif ind == knd+2
                    tempvalue = (k-gIw0(ind)*m)/(gIw0(ind-1)-gIw0(ind))/m; 
                else
                    tempvalue = 0;
                end
            elseif L_interp_type == 4 % Polynomial_plus_Constant
                if k <= gI(end-1)*m
                    if knd < pI
                        tempvalue = k/gI(knd)/m;
                        for ind = 1:pI-1
                            if knd ~= ind
                                tempvalue = tempvalue*(k-gI(ind)*m)/(gI(knd)-gI(ind))/m;
                            end
                        end
                    else
                        tempvalue = 0;
                    end
                else
                    if knd == pI
                        tempvalue = 1;
                    else
                        tempvalue = 0;
                    end
                end
            elseif L_interp_type == 7 % Constant_plus_Polynomial
                if k >= gI(1)*m
                    if knd > 1
                        tempvalue = (k-gI(1)*m)/(gI(knd)-gI(1))/m;
                    else
                        tempvalue = 1;
                    end
                    for ind = 2:pI
                        if knd ~= ind
                            tempvalue = tempvalue*(k-gI(ind)*m)/(gI(knd)-gI(ind))/m;
                        end
                    end
                else
                    if knd == 1
                        tempvalue = 1;
                    else
                        tempvalue = 0;
                    end
                end
            elseif L_interp_type == 5 % Piecewise_Cubic
                ind = 1;
                while k >= gIw0(ind)*m
                    ind = ind + 1;
                    if ind+1 > length(gIw0); break; end
                    if k < gIw0(ind)*m; break; end
                end
                if ind == knd+1
                    L = gIw0(ind)*m - gIw0(ind-1)*m;
                    x = k - gIw0(ind-1)*m;
                    tempvalue = (3*L*x^2-2*x^3)/L^3;
                elseif ind == knd+2
                    L = gIw0(ind)*m - gIw0(ind-1)*m;
                    x = k - gIw0(ind-1)*m;
                    tempvalue = (L^3-3*L*x^2+2*x^3)/L^3;
                else
                    tempvalue = 0;
                end
            elseif L_interp_type == 6 % Makima
                temppt = zeros(size(gIw0));   temppt(knd+1) = 1;
                tempvalue = interp1(gIw0*m,temppt,k,Ltype);
            end
            W(jnd,knd,lnd) = tempvalue;
        end
        if L_interp_type == 0 % Polynomial
            tempvalue = 1;
            for ind = 1:pI
                tempvalue = tempvalue*(k-gI(ind)*m)/(-gI(ind)*m);
            end
        elseif L_interp_type == 1 % Bezier
            % n = pI; i = 0; t = k/m;
            tempvalue = nchoosek(pI,0)*(k/m)^0*(1-(k/m))^(pI-0);
        elseif L_interp_type == 2 % Constant
            % tempvalue = 1/(m*p+1);
            tempvalue = 0;
        elseif L_interp_type == 3 % Piecewise_Linear
            ind = 1;
            % while k >= gIw0(ind)*m
            %     ind = ind + 1;
            %     if ind+1 > length(gIw0); ind = ind - 1; break; end
            %     if k < gIw0(ind+1)*m; break; end
            % end
            % if ind == 1
            %     tempvalue = (k-gIw0(ind+1)*m)/(gIw0(ind)-gIw0(ind+1))/m; 
            % else
            %     tempvalue = 0;
            % end
            while k >= gIw0(ind)*m
                ind = ind + 1;
                if ind+1 > length(gIw0); break; end
                if k < gIw0(ind)*m; break; end
            end
            if ind == 2
                tempvalue = (k-gIw0(ind)*m)/(gIw0(ind-1)-gIw0(ind))/m; 
            else
                tempvalue = 0;
            end
        elseif L_interp_type == 4 % Polynomial_plus_Constant
            if k <= gI(end-1)*m
                tempvalue = 1;
                for ind = 1:pI-1
                    tempvalue = tempvalue*(k-gI(ind)*m)/(-gI(ind)*m);
                end
            else
                tempvalue = 0;
            end
        elseif L_interp_type == 7 % Constant_plus_Polynomial
            tempvalue = 0;
        elseif L_interp_type == 5 % Piecewise_Cubic
            ind = 1;
            while k >= gIw0(ind)*m
                ind = ind + 1;
                if ind+1 > length(gIw0); break; end
                if k < gIw0(ind)*m; break; end
            end
            if ind == 2
                L = gIw0(ind)*m - gIw0(ind-1)*m;
                x = k - gIw0(ind-1)*m;
                tempvalue = (L^3-3*L*x^2+2*x^3)/L^3;
            else
                tempvalue = 0;
            end
        elseif L_interp_type == 6 % Makima
            temppt = zeros(size(gIw0));   temppt(1) = 1;
            tempvalue = interp1(gIw0*m,temppt,k,Ltype);
        end
        w(jnd,lnd) = tempvalue;
    end
end