function [What,what,CC_interp_type] = weights_B(Btype, ghat, pI, m, p, g, dt)
%%% Weight functions for interpolation of kinematic quantities
%%% INPUT:
%   Btype: SimpleLinear, Polynomial, Polynomial_include_stage, SimpleAverage, MeanValue, Piecewise_Linear, Piecewise_Linear_include_stage
%   ghat: gammahat_i, splitting ratio for constraint conditions
%   pI: number of constraint conditions
%   m: time-step ratio
%   p: number of stage
%   g: gamma, splitting ratio for states
%   dt: time-step
%%% OUTPUT:
%   What, what: weight functions
%   CC_interp_type

switch Btype
    case 'SimpleLinear' % Default
        CC_interp_type = 0;
    case 'Polynomial'
        CC_interp_type = 1;
    case 'Polynomial_include_stage'
        CC_interp_type = 2;
        if (length(unique(g)) ~= length(g))
            error('gamma in subdomains should be distinguish to use Polynomial interpolation including all stages for continuity constraints');
        end
    case 'SimpleAverage'
        CC_interp_type = 3;
    case 'MeanValue'
        CC_interp_type = 4;
    case 'Piecewise_Linear'
        CC_interp_type = 5;
    case 'Piecewise_Linear_include_stage'
        CC_interp_type = 6;
        if iscolumn(g); gw0 = zeros(1+m*p,1); else; gw0 = zeros(1,1+m*p); end
        for knd = 1:m
            gw0(1+((knd-1)*p+1:knd*p)) = g + knd-1;
        end
        [gsw0,is] = sort(gw0);
end
what = zeros(pI,1);
if CC_interp_type == 0 % Simple Linear
    What = zeros(pI,1);
    for jnd = 1:pI
        what(jnd) = 1 - ghat(jnd);
        What(jnd) = ghat(jnd);
    end
elseif CC_interp_type == 1 % Polynomial
    What = zeros(pI,m);
    for jnd = 1:pI
        for knd = 1:m
            tempvalue = (ghat(jnd)*m)/(knd);
            for ind = 1:m
                if knd ~= ind
                    tempvalue = tempvalue*(ghat(jnd)*m-ind)/(knd-ind);
                end
            end
            What(jnd,knd) = tempvalue;
        end
        tempvalue = 1;
        for ind = 1:m
            tempvalue = tempvalue*(ghat(jnd)*m-ind)/(0-ind);
        end
        what(jnd) = tempvalue;
    end
elseif CC_interp_type == 2 % Polynomial_include_stage
    What = zeros(pI,m*p);
    for jnd = 1:pI
        for knd = 1:m*p
            gk = mod(knd,p); if gk==0; gk = p; end
            k = floor((knd-1)/p); kndt = k + g(gk);
            tempvalue = (ghat(jnd)*m)/(kndt);
            for ind = 1:m*p
                if knd ~= ind
                    gk = mod(ind,p); if gk==0; gk = p; end
                    k = floor((ind-1)/p); indt = k + g(gk);
                    tempvalue = tempvalue*(ghat(jnd)*m-indt)/(kndt-indt);
                end
            end
            What(jnd,knd) = tempvalue;
        end
        tempvalue = 1;
        for ind = 1:m*p
            gk = mod(ind,p); if gk==0; gk = p; end
            k = floor((ind-1)/p); indt = k + g(gk);
            tempvalue = tempvalue*(ghat(jnd)*m-indt)/(0-indt);
        end
        what(jnd) = tempvalue;
    end
elseif CC_interp_type == 3 % Simple Average
    What = zeros(pI,1);
    for jnd = 1:pI
        what(jnd) = 0.5;
        What(jnd) = 0.5;
    end
elseif CC_interp_type == 4 % Mean Value
    What = zeros(pI,m);
    what = zeros(pI,1);

    What(:,1:m-1) = dt;
    What(:,m) = dt/2;
    what(:,1) = dt/2;
elseif CC_interp_type == 5 % Piecewise_Linear
    for jnd = 1:pI
        k = ghat(jnd)*m;
        ind = 1;
        while k >= ind-1
            ind = ind + 1;
            if ind > m+1; ind = ind-1; break; end
            if k < ind-1; break; end
        end        

        for indd = 1:1+m
            if indd == ind-1
                % tempvalue = (k-(ind-1))/((ind-2)-(ind-1)); 
                tempvalue = -k+ind-1; 
            elseif indd == ind
                % tempvalue = (k-(ind-2))/((ind-1)-(ind-2)); 
                tempvalue = k-ind+2; 
            else
                tempvalue = 0;
            end
            if indd == 1
                what(jnd) = tempvalue;
            else
                What(jnd,indd-1) = tempvalue;
            end
        end
    end
elseif CC_interp_type == 6 % Piecewise_Linear_include_stage
    What = zeros(pI,m*p);
    for jnd = 1:pI
        k = ghat(jnd)*m;
        ind = 1;
        while k >= gsw0(ind)
            ind = ind + 1;
            if ind > length(gsw0); ind = ind - 1; break; end
            if k < gsw0(ind); break; end
        end        
        
        Whattemp = zeros(1+m*p,1);
        for indd = 1:1+m*p
            if indd == ind-1
                Whattemp(indd) = (k-gsw0(ind))/(gsw0(ind-1)-gsw0(ind)); 
            elseif indd == ind
                Whattemp(indd) = (k-gsw0(ind-1))/(gsw0(ind)-gsw0(ind-1)); 
            end
        end
        Whattemp = Whattemp(is);

        What(jnd,:) = Whattemp(2:end);
        what(jnd) = Whattemp(1);
    end
end
