% PaperII_SPVF_Surrogate.m
% Run the whole script. No inputs or additional toolboxes are required.
% Local functions are defined at the end of this script.
%
% This script analyzes equilibria of the effect-averaged autonomous
% surrogate. It does not calculate equilibria of the pulsed system.

clearvars
clc

out = struct();

% Published SPVF basis. State order: M, T, D, E, R.
B = [-.123       -.978       -.167        1.828e-6  -3.352e-6
      3.912e-5    4.466e-5   -3.074e-4   -.93        .366
     -5.595e-6   -5.445e-6    5.061e-5   -.366      -.93
     -.126       -.151        .98        -2.726e-4   1.622e-4
      .984       -.141       .104         1.92e-7    5.294e-7];

% Numerical scales for M, T, D, E, R.
stateScale = [1; 1e9; 1e5; 1e6; 1e4];

% ODE relative tolerance.
tol = 4e-10;

% Table 4 reference tumor burdens.
baselineTumors = [1.9e7, 8.3e7];
patientNames = {'I','II'};
regimenNames = {'Induction','Induction + maintenance'};

% Calibration period.
horizon = 365;

% Tables for the printed output.
records = cell(4,8);
coefficientRows = cell(4,4);
equilibriumRows = cell(4,7);
rootRows = cell(4,5);

% Diagnostics retained in the output structure.
out.audit = struct([]);

for patient = 1:2
    Tref = baselineTumors(patient);

    for regimen = 1:2
        row = 2*(patient-1) + regimen;

        starts = 0:7:35;
        if regimen == 2
            starts = [starts, 70:28:210];
        end

        fprintf('\nCase: Patient %s, %s\n', ...
            patientNames{patient}, regimenNames{regimen});

        % Calibrate the autonomous surrogate from the prescribed schedule.
        c = calibrateSurrogate(Tref, regimen == 2, horizon);
        coefficientRows(row,:) = {patientNames{patient}, ...
            regimenNames{regimen}, c.dc, c.h};

        % Find roots with Newton corrections in the published SPVF basis.
        seeds = [10, Tref*[.35,.50,.70,.85,1.05], .9e9];
        spvfRoots = zeros(5,0);

        for Tseed = seeds
            seed = immuneBalances(Tseed,c);
            x = spvfNewton(seed,c,B,stateScale);

            if ~isempty(x) && ...
                    (isempty(spvfRoots) || ...
                    all(abs(spvfRoots(2,:)-x(2)) > 100))
                spvfRoots(:,end+1) = x; %#ok<SAGROW>
            end
        end

        [~,order] = sort(spvfRoots(2,:));
        spvfRoots = spvfRoots(:,order);

        % Independently find roots by solving the immune balances and
        % then the remaining tumor equation.
        directRoots = findDirectRoots(c);

        assert(isequal(size(spvfRoots),[5,3]) && ...
               isequal(size(directRoots),[5,3]), ...
               'The two calculations did not identify three roots.');

        scaledDifference = abs((spvfRoots-directRoots)./stateScale);
        maxRootDifference = max(scaledDifference(:));

        assert(maxRootDifference < 2e-7, ...
               'SPVF and independent root calculations disagree.');

        % Check all five equilibrium equations and full-Jacobian stability.
        scaledResidual = zeros(1,3);
        maxRealEigenvalue = zeros(1,3);

        for k = 1:3
            scaledResidual(k) = ...
                norm(field(spvfRoots(:,k),c)./stateScale,inf);

            J = jacobianAt(spvfRoots(:,k),c);
            maxRealEigenvalue(k) = max(real(eig(J)));
        end

        assert(max(scaledResidual) < 1e-10, ...
               'At least one root has an excessive equilibrium residual.');

        assert(maxRealEigenvalue(1) < 0 && ...
               maxRealEigenvalue(2) > 0 && ...
               maxRealEigenvalue(3) < 0, ...
               'The expected stable/unstable/stable root pattern was not found.');

        % Follow the autonomous surrogate from the Table 3 initial state
        % to identify which stable equilibrium attracts that initial state.
        [finalState,firstDayBelowOne,tumorDay365] = ...
            followSurrogate(Tref,c);

        distances = max(abs((spvfRoots-finalState)./stateScale),[],1);
        [distance,stableIndex] = min(distances);

        assert(distance < 2e-7 && maxRealEigenvalue(stableIndex) < 0, ...
               'The trajectory did not approach a verified stable root.');

        % Use the independently calculated root for the reported state.
        stableState = directRoots(:,stableIndex);

        equilibriumRows(row,:) = {patientNames{patient}, ...
            regimenNames{regimen}, stableState(1), stableState(2), ...
            stableState(3), stableState(4), stableState(5)};

        records(row,:) = {patientNames{patient}, regimenNames{regimen}, ...
            stableState(1), stableState(2), tumorDay365, ...
            firstDayBelowOne, maxRealEigenvalue(stableIndex), ...
            max(scaledResidual)};

        % Keep all three roots and their stability checks for inspection.
        out.audit(row).coefficients = c;
        out.audit(row).spvfRoots = spvfRoots;
        out.audit(row).independentRoots = directRoots;
        out.audit(row).maxRealEigenvalues = maxRealEigenvalue;
        out.audit(row).scaledResiduals = scaledResidual;
        out.audit(row).maxRootDifference = maxRootDifference;
    end
end

% Calibration coefficients used in each case-specific surrogate.
out.coefficients = cell2table(coefficientRows, ...
    'VariableNames', {'Patient','Regimen','c_D','h'});

% Stable equilibria, with all five state variables.
out.stableEquilibria = cell2table(equilibriumRows, ...
    'VariableNames', {'Patient','Regimen','M_uM','T_cells', ...
                      'D_cells','E_cells','R_cells'});

% Additional trajectory and stability diagnostics.
out.results = cell2table(records, ...
    'VariableNames', {'Patient','Regimen','M_uM','StableTumor_cells', ...
                      'TumorDay365_cells','FirstDayBelowOne', ...
                      'LargestRealEigenvalue','MaxScaledResidual'});

disp('Calibration coefficients:')
disp(out.coefficients)

disp('Stable equilibria of the autonomous surrogate:')
disp(out.stableEquilibria)

disp('Trajectory and numerical checks:')
disp(out.results)

fprintf(['FirstDayBelowOne is NaN if no downward crossing of ' ...
         'one cell was found.\n']);


function immune = initialImmune()
% Untreated immune steady state, using the effector equation in the model.
    D = 1032/.347;
    R = .072*D/.72;
    E = 9.12*D/(.2 + 1.44e-5*R);
    immune = [D; E; R];
end


function c = calibrateSurrogate(Tref,maintenance,horizon)
% Calibrate the effect-averaged surrogate over the prescribed schedule.
% Tref is held fixed only during this calibration.

    starts = 0:7:35;
    if maintenance
        starts = [starts, 70:28:210];
    end

    assert(horizon >= starts(end)+1/12, ...
        'The averaging period ends before the final instillation.');

    edges = unique([starts, starts+1/12, ...
                    starts+1/12+1, starts+1/12+3, horizon]);
    edges = edges(edges <= horizon);

    immuneScale = [1e4; 1e5; 1e3];
    immune0 = initialImmune();

    % The first three variables are scaled D, E, R. The next six integrate:
    % D, E, R, q, q*(1-D/b), and E*exp(-tumor/T-capacity * R * s).
    y = [immune0./immuneScale; zeros(6,1)];
    M0 = 0;

    options = odeset('RelTol',2e-9,'AbsTol',2e-11);

    for i = 1:numel(edges)-1
        lo = edges(i);
        hi = edges(i+1);

        inputRate = 28740*any(lo == starts);

        drug = @(t) M0*exp(-21.05*(t-lo)) ...
            -(inputRate/21.05)*expm1(-21.05*(t-lo));

        [time,Y] = ode15s( ...
            @(t,z) calibrationRHS(z,drug(t),Tref), ...
            [lo hi],y,options);

        assert(abs(time(end)-hi) < 1e-7, ...
            'Calibration integration stopped before the interval ended.');

        y = Y(end,:).';
        M0 = drug(hi);
    end

    means = y(4:end)/horizon;

    d = means(1);       % Mean D in units of 1e4 cells.
    e = means(2);       % Mean E in units of 1e5 cells.
    r = means(3);       % Mean R in units of 1e3 cells.
    qbar = means(4);    % Mean MMC effect q.
    meanActivation = means(5);
    meanKilling = means(6);

    c.M = 75*qbar/(1-qbar);
    c.dc = meanActivation/(qbar*(1-d/10));

    % R is converted from units of 1e3 cells to cells in this denominator.
    c.h = -log(meanKilling/e) / ...
        ((Tref/1e9)*(1000*r)*(1-qbar));

    c.referenceTumor = Tref;
    c.horizon = horizon;
end


function dz = calibrationRHS(z,M,Tref)
% RHS for the calibration trajectories and accumulated time averages.

    d = z(1);
    e = z(2);
    r = z(3);

    D = 1e4*d;
    E = 1e5*e;
    R = 1e3*r;

    q = M/(75+M);
    s = 75/(75+M);

    dz = [ ...
        (1032-.347*D+5.2*2.3*Tref*q*(1-D/1e5))/1e4;
        (9.12*D-.2*E-1.44e-5*R*E)/1e5;
        (.072*D*s-.72*R-.0125*R*q)/1e3;
        d;
        e;
        r;
        q;
        q*(1-D/1e5);
        e*exp(-(Tref/1e9)*R*s)];
end


function state = immuneBalances(T,c)
% Solve the D, E, and R equilibrium balances at a trial tumor burden T.

    q = c.M/(75+c.M);

    activation = c.dc*5.2*2.3*T*q;

    D = (1032+activation)/(.347+activation/1e5);
    R = .072*D*(1-q)/(.72+.0125*q);
    E = 9.12*D/(.2+1.44e-5*R);

    state = [c.M; T; D; E; R];
end


function [tumorRate,immuneRates] = rates(state,c)
% Per-capita tumor rate and immune-cell rates of the surrogate.

    M = state(1);
    T = state(2);
    D = state(3);
    E = state(4);
    R = state(5);

    q = M/(75+M);
    s = 75/(75+M);

    tumorRate = .023*(1-T/1e9)*s ...
        -2.3*q ...
        -3.7e-6*E*exp(-c.h*(T/1e9)*R*s);

    immuneRates = [ ...
        1032-.347*D+c.dc*5.2*2.3*T*q*(1-D/1e5);
        9.12*D-.2*E-1.44e-5*R*E;
        .072*D*s-.72*R-.0125*R*q];
end


function f = field(state,c)
% Five equilibrium equations in the original state variables.

    [tumorRate,immuneRates] = rates(state,c);
    f = [ ...
        21.05*(c.M-state(1));
        state(2)*tumorRate;
        immuneRates];
end


function J = jacobianAt(state,c)
% Complex-step approximation of the full 5-by-5 Jacobian.

    J = zeros(5);

    for i = 1:5
        perturbed = state;
        perturbed(i) = perturbed(i) + 1i*1e-22;
        J(:,i) = imag(field(perturbed,c))/1e-22;
    end
end


function state = spvfNewton(state,c,B,scale)
% Newton root solve using the published SPVF coordinate basis.
% Both coordinate blocks are updated at each accepted Newton step.

    for iteration = 1:70
        f = field(state,c);
        errorSize = norm(f./scale,inf);

        if errorSize < 4e-13
            return
        end

        J = B\(jacobianAt(state,c)*B);
        rhs = -(B\f);

        slow = 1:3;
        fast = 4:5;

        if rcond(J(fast,fast)) <= 1e-13
            state = [];
            return
        end

        solved = J(fast,fast)\[J(fast,slow),rhs(fast)];
        coupling = solved(:,1:3);
        offset = solved(:,4);

        reduced = J(slow,slow)-J(slow,fast)*coupling;

        if rcond(reduced) <= 1e-13
            state = [];
            return
        end

        ds = reduced\(rhs(slow)-J(slow,fast)*offset);
        df = offset-coupling*ds;
        step = B*[ds;df];

        accepted = false;

        for power = 0:23
            candidate = state + step*2^(-power);

            if candidate(2) >= -1e-4 && all(candidate(3:5) > 0)
                candidateError = ...
                    norm(field(candidate,c)./scale,inf);

                if candidateError < errorSize
                    state = candidate;
                    accepted = true;
                    break
                end
            end
        end

        if ~accepted
            state = [];
            return
        end
    end

    state = [];
end


function roots = findDirectRoots(c)
% Independent calculation: solve immune balances at each T, then find
% sign changes in the remaining per-capita tumor equilibrium equation.

    tumorGrid = [0, logspace(-2,9,801)];

    tumorEquation = @(T) ...
        rates(immuneBalances(T,c),c);

    values = arrayfun(tumorEquation,tumorGrid);
    crossings = find(values(1:end-1).*values(2:end) < 0);

    roots = immuneBalances(0,c);

    for i = crossings(:).'
        Troot = fzero(tumorEquation,tumorGrid(i:i+1));
        roots(:,end+1) = immuneBalances(Troot,c); %#ok<AGROW>
    end
end


function [finalState,firstDayBelowOne,tumorDay365] = followSurrogate(Tref,c)
% Follow the autonomous surrogate from the Table 3 initial state.
% The effective MMC concentration approaches c.M from M(0)=0.

    immuneScale = [1e4;1e5;1e3];
    immune0 = initialImmune();

    y = [log(Tref); immune0./immuneScale];

    drug = @(t) -c.M*expm1(-21.05*t);

    options = odeset('RelTol',2e-9,'AbsTol',2e-11, ...
                     'Events',@oneCellEvent);

    edges = [0,1,365,3650];
    firstDayBelowOne = NaN;
    tumorDay365 = NaN;

    for i = 1:numel(edges)-1
        [time,Y,eventTimes] = ode15s( ...
            @(t,z) followRHS(z,c,drug(t)), ...
            edges(i:i+1),y,options);

        assert(abs(time(end)-edges(i+1)) < 1e-6, ...
            'Surrogate trajectory integration stopped early.');

        if isnan(firstDayBelowOne) && ~isempty(eventTimes)
            firstDayBelowOne = eventTimes(1);
        end

        y = Y(end,:).';

        if edges(i+1) == 365
            tumorDay365 = exp(y(1));
        end
    end

    finalState = [c.M; exp(y(1)); y(2:4).*immuneScale];
end


function dy = followRHS(y,c,M)
% RHS for the surrogate trajectory, with log(T) to resolve T=1 accurately.

    immuneScale = [1e4;1e5;1e3];
    state = [M; exp(y(1)); y(2:4).*immuneScale];

    [tumorRate,immuneRates] = rates(state,c);

    dy = [tumorRate; immuneRates./immuneScale];
end


function [value,isterminal,direction] = oneCellEvent(~,y)
% Detect downward crossings of the one-cell tumor threshold.

    value = y(1);       % log(T)=0 means T=1 cell.
    isterminal = 0;     % Record the crossing and continue integration.
    direction = -1;     % Downward crossing only.
end
