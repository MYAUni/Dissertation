% PaperII_SPVF_Surrogate_Equilibria_PublishedBasis.m
% Run the entire script. No inputs are required.
% Requires MATLAB's Optimization Toolbox for fsolve.
%
% The script calibrates the autonomous surrogate and computes its
% equilibria using the published SPVF transformation:
%   x = A*V, where A = B.'
%   V = A\x
%
% Physical state order: V = [M; T; D; E; R].
% SPVF coordinate order: x = [x1; x2; x3; x4; x5].
% Published split: x1:x3 slow; x4:x5 fast.

clear
clc

% Published eigenvector matrix. The published coordinate transformation
% places the eigenvectors in rows: x = A*V, with A = B.'.
B = [-.123       -.978       -.167        1.828e-6  -3.352e-6
      3.912e-5    4.466e-5   -3.074e-4   -.93        .366
     -5.595e-6   -5.445e-6    5.061e-5   -.366      -.93
     -.126       -.151        .98        -2.726e-4   1.622e-4
      .984       -.141        .104        1.92e-7    5.294e-7];

A = B.';

% Scales for physical variables and their balances.
stateScale = [1; 1e9; 1e5; 1e6; 1e4];
balanceScale = [25; 1e9; 1e5; 1e6; 1e4];

% Scales for SPVF coordinates and transformed balances.
xScale = abs(A)*stateScale;
gScale = abs(A)*balanceScale;

T0values = [1.9e7, 8.3e7];
patientNames = {'Patient I','Patient II'};
regimenNames = {'Induction','Induction + maintenance'};

% Preserve the initial-effector convention used in the current code.
initialSign = +1;

options = optimset('Display','off', ...
                   'TolFun',1e-11, ...
                   'TolX',1e-11, ...
                   'MaxIter',500, ...
                   'MaxFunEvals',10000);

rows = cell(4,12);
row = 0;

for patient = 1:2
    Tref = T0values(patient);

    for regimen = 1:2
        row = row + 1;
        maintenance = (regimen == 2);

        % Calibrate the fixed coefficients of this patient/regimen surrogate.
        c = calibrateSurrogate(Tref,maintenance,365,initialSign);

        % The trajectory endpoint supplies a starting guess.
        % It is not fixed as an equilibrium coordinate.
        Vseed = trajectorySeed(Tref,c,initialSign);
        xseed = A*Vseed;
        zseed = xseed./xScale;

        zslow0 = zseed(1:3);
        zfast0 = zseed(4:5);

        % Solve the slow equations. At each slow-coordinate trial,
        % the inner solve recalculates the fast-coordinate equilibrium.
        [zslow,~,~] = fsolve( ...
            @(zs) reducedSlowResidual( ...
                zs,zfast0,c,A,xScale,gScale,options), ...
            zslow0,options);

        % Recalculate the fast-coordinate equilibrium at the final
        % slow-coordinate values.
        [zfast,~,~] = fsolve( ...
            @(zf) fastEquations( ...
                zslow,zf,c,A,xScale,gScale), ...
            zfast0,options);

        % Check the transformed slow and fast equations at one point.
        zstar = [zslow; zfast];
        transformedResidual = spvfBalances(zstar,c,A,xScale,gScale);
        slowResidual = norm(transformedResidual(1:3),inf);
        fastBalanceResidual = norm(transformedResidual(4:5),inf);

        % Map back to (M,T,D,E,R) and check all five original equations.
        xstar = xScale.*zstar;
        Vstar = A\xstar;
        physicalResidual = norm( ...
            surrogateField(Vstar,c)./stateScale,inf);

        % Print the transformed equilibrium for Case I, maintenance.
        if patient == 1 && regimen == 2
            fprintf('U* for Patient I, induction + maintenance:\n');
            fprintf('%.15g\n',xstar);
        end

        assert(slowResidual < 1e-7, ...
            'The final slow-equation residual is too large.');
        assert(fastBalanceResidual < 1e-7, ...
            'The final fast-equation residual is too large.');
        assert(physicalResidual < 1e-7, ...
            'The mapped point does not satisfy all five surrogate equations.');

        % Assess stability using the full five-variable surrogate Jacobian.
        J = surrogateJacobian(Vstar,c);
        fullMaxReal = max(real(eig(J)));

        % Diagnostic for the 2-by-2 fast-coordinate block.
        Jtransformed = A*J/A;
        fastBlockMaxReal = max(real(eig(Jtransformed(4:5,4:5))));

        Tdisplay = Vstar(2);
        if abs(Tdisplay) < 1e-6
            Tdisplay = 0;
        end

        rows(row,:) = {patientNames{patient},regimenNames{regimen}, ...
            c.M,c.dc,c.h,Vstar(1),Tdisplay,Vstar(3),Vstar(4),Vstar(5), ...
            fullMaxReal,physicalResidual};

        if fastBlockMaxReal > 0
            fprintf(['Diagnostic: the isolated fast-coordinate block has ' ...
                     'a positive eigenvalue for %s, %s. Stability of the ' ...
                     'full surrogate is assessed separately.\n'], ...
                     patientNames{patient},regimenNames{regimen});
        end
    end
end

results = cell2table(rows,'VariableNames', ...
    {'Patient','Regimen','c_M_uM','c_D','h','M_equilibrium_uM', ...
     'T_equilibrium_cells','D_equilibrium_cells','E_equilibrium_cells', ...
     'R_equilibrium_cells','FullJacobianMaxReal','MaxScaledResidual'});

disp(results)
fprintf(['MaxScaledResidual is the maximum absolute residual of the five ' ...
         'original surrogate equations after mapping back to (M,T,D,E,R).\n']);


function c = calibrateSurrogate(Tref,maintenance,H,initialSign)
    starts = 0:7:35;
    if maintenance
        starts = [starts,70:28:210];
    end

    assert(H >= starts(end)+1/12, ...
        'The averaging horizon cuts off a prescribed dose.');

    edges = unique([starts,starts+1/12,starts+1/12+1, ...
                    starts+1/12+3,H]);
    edges = edges(edges <= H);

    immuneScale = [1e4;1e5;1e3];
    y = [initialImmune(initialSign)./immuneScale; zeros(6,1)];
    M0 = 0;
    odeOptions = odeset('RelTol',2e-9,'AbsTol',2e-11);

    for k = 1:numel(edges)-1
        lo = edges(k);
        hi = edges(k+1);
        input = 28740*any(lo == starts);

        drug = @(t) M0*exp(-21.05*(t-lo)) ...
            -(input/21.05)*expm1(-21.05*(t-lo));

        [time,Y] = ode15s( ...
            @(t,z) calibrationRHS(z,drug(t),Tref), ...
            [lo hi],y,odeOptions);

        assert(abs(time(end)-hi) < 1e-7, ...
            'Calibration integration stopped before the interval ended.');

        y = Y(end,:).';
        M0 = drug(hi);
    end

    means = y(4:end)/H;
    meanDscaled = means(1);
    meanEscaled = means(2);
    meanRscaled = means(3);
    meanQ = means(4);

    c.M = 75*meanQ/(1-meanQ);
    c.dc = means(5)/(meanQ*(1-meanDscaled/10));
    c.h = -log(means(6)/meanEscaled) / ...
        ((Tref/1e9)*(1000*meanRscaled)*(1-meanQ));
end


function immune = initialImmune(initialSign)
    D = 1032/.347;
    R = .072*D/.72;
    E = 9.12*D/(.2 + initialSign*1.44e-5*R);
    immune = [D;E;R];
end


function dz = calibrationRHS(z,M,Tref)
    D = 1e4*z(1);
    E = 1e5*z(2);
    R = 1e3*z(3);

    q = M/(75+M);
    s = 75/(75+M);

    dz = [(1032-.347*D+5.2*2.3*Tref*q*(1-D/1e5))/1e4;
          (9.12*D-.2*E-1.44e-5*R*E)/1e5;
          (.072*D*s-.72*R-.0125*R*q)/1e3;
          z(1);
          z(2);
          z(3);
          q;
          q*(1-D/1e5);
          z(2)*exp(-(Tref/1e9)*R*s)];
end


function Vseed = trajectorySeed(T0,c,initialSign)
    immuneScale = [1e4;1e5;1e3];
    y = [log(T0); initialImmune(initialSign)./immuneScale];
    odeOptions = odeset('RelTol',2e-9,'AbsTol',2e-11);

    [time,Y] = ode15s( ...
        @(t,z) surrogateTrajectoryRHS(t,z,c), ...
        [0 3650],y,odeOptions);

    assert(abs(time(end)-3650) < 1e-6, ...
        'Surrogate trajectory integration stopped early.');

    yend = Y(end,:).';
    Mend = c.M*(-expm1(-21.05*3650));
    Vseed = [Mend; exp(yend(1)); yend(2:4).*immuneScale];
end


function dz = surrogateTrajectoryRHS(t,z,c)
    M = c.M*(-expm1(-21.05*t));
    T = exp(z(1));
    immuneScale = [1e4;1e5;1e3];
    D = z(2)*immuneScale(1);
    E = z(3)*immuneScale(2);
    R = z(4)*immuneScale(3);

    [g,immune] = surrogateRates([M;T;D;E;R],c);
    dz = [g; immune./immuneScale];
end


function r = reducedSlowResidual(zslow,zfast0,c,A,xScale,gScale,options)
    [zfast,~,~] = fsolve( ...
        @(zf) fastEquations(zslow,zf,c,A,xScale,gScale), ...
        zfast0,options);

    balances = spvfBalances([zslow;zfast],c,A,xScale,gScale);

    if any(~isfinite(balances)) || norm(balances(4:5),inf) > 1e-7
        r = 1e3*ones(3,1);
    else
        r = balances(1:3);
    end
end


function r = fastEquations(zslow,zfast,c,A,xScale,gScale)
    balances = spvfBalances([zslow;zfast],c,A,xScale,gScale);
    r = balances(4:5);
end


function balances = spvfBalances(z,c,A,xScale,gScale)
    x = xScale.*z;
    V = A\x;
    balances = (A*surrogateField(V,c))./gScale;
end


function F = surrogateField(V,c)
    [g,immune] = surrogateRates(V,c);
    F = [21.05*(c.M-V(1));
         V(2)*g;
         immune];
end


function [g,immune] = surrogateRates(V,c)
    M = V(1);
    T = V(2);
    D = V(3);
    E = V(4);
    R = V(5);

    q = M/(75+M);
    s = 75/(75+M);

    g = .023*(1-T/1e9)*s - 2.3*q ...
        - 3.7e-6*E*exp(-c.h*(T/1e9)*R*s);

    immune = [1032-.347*D+c.dc*5.2*2.3*T*q*(1-D/1e5);
              9.12*D-.2*E-1.44e-5*R*E;
              .072*D*s-.72*R-.0125*R*q];
end


function J = surrogateJacobian(V,c)
    J = zeros(5);
    stateScale = [1;1e9;1e5;1e6;1e4];

    for k = 1:5
        step = 1e-22*max(stateScale(k),abs(V(k)));
        Vcomplex = V;
        Vcomplex(k) = Vcomplex(k) + 1i*step;
        J(:,k) = imag(surrogateField(Vcomplex,c))/step;
    end
end