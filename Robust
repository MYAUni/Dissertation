function study = Robust(previous)
% Paper II: DC production rate and tumor clearance under MMC induction.
%
%   study = Robust(results)   Use the original 1,000 parameter pairs.
%   study = Robust            Resume, or start a reproducible fresh run.
%
% No additional MATLAB files or toolboxes are required.

if nargin == 0
    previous = [];
end

nPairs = 1000;
d0Rates = 1032 .* 10.^((0:20)/20);
checkpoint = fullfile(pwd, 'PaperII_Robust_21rates.mat');

if ~isempty(previous)
    required = {'Eta','P4','DayLow','DayHigh','DayHighSuppressionRemoved'};
    assert(istable(previous) && height(previous) == nPairs && ...
           all(ismember(required, previous.Properties.VariableNames)), ...
           'Pass the results table from the original 1,000-pair analysis.');

    parameters = [previous.Eta, previous.P4];
    assert(all(isfinite(parameters(:)) & parameters(:) > 0), ...
           'Eta and P4 must contain positive, finite values.');

    priorDays = [previous.DayLow, previous.DayHigh, ...
                 previous.DayHighSuppressionRemoved];
    assert(all(isnan(priorDays(:)) | ...
           (priorDays(:) >= 0 & priorDays(:) <= 365)), ...
           'Clearance days must be between 0 and 365, or NaN for persistence.');
end

if isfile(checkpoint)
    saved = load(checkpoint, 'study');
    study = saved.study;

    assert(isequal(study.d0Rates, d0Rates) && numel(study.eta) == nPairs, ...
           'The checkpoint belongs to a different parameter scan.');

    if ~isempty(previous)
        assert(isequal(study.eta, previous.Eta) && ...
               isequal(study.p4, previous.P4), ...
               ['The checkpoint contains different parameter pairs. ' ...
                'Use another current folder to start this cohort.']);
        if study.usedPriorEndpoints
            assert(isequaln(study.days(:,1), previous.DayLow) && ...
                   isequaln(study.days(:,end), previous.DayHigh) && ...
                   isequaln(study.controlDays, previous.DayHighSuppressionRemoved), ...
                   'The supplied endpoint results differ from the checkpoint.');
        end
    end

    fprintf('Resuming after %d of %d completed pairs.\n', ...
            study.completed, nPairs);
else
    study.d0Rates = d0Rates;
    study.days = nan(nPairs, numel(d0Rates));
    study.controlDays = nan(nPairs, 1);
    study.completed = 0;
    study.usedPriorEndpoints = ~isempty(previous);

    if study.usedPriorEndpoints
        study.eta = previous.Eta;
        study.p4 = previous.P4;
        study.days(:,1) = previous.DayLow;
        study.days(:,end) = previous.DayHigh;
        study.controlDays = previous.DayHighSuppressionRemoved;
        fprintf('Using the original pairs, endpoints and matched controls.\n');
    else
        % Sample uniformly from half to twice each baseline value.
        % Use a local random stream so the caller's RNG state is preserved.
        stream = RandStream('mt19937ar', 'Seed', 1);
        u = rand(stream, nPairs, 2);
        study.eta = 0.072 .* (0.5 + 1.5 .* u(:,1));
        study.p4  = 1.44e-5 .* (0.5 + 1.5 .* u(:,2));
        fprintf('Starting a fixed-seed cohort with freshly computed endpoints.\n');
    end

    saveCheckpoint(checkpoint, study);
end

if study.usedPriorEndpoints
    columnsToRun = 2:(numel(d0Rates) - 1);
else
    columnsToRun = 1:numel(d0Rates);
end

for pair = (study.completed + 1):nPairs
    eta = study.eta(pair);
    p4  = study.p4(pair);

    % Same eta and p4 throughout this row. Only d0 varies.
    for col = columnsToRun
        study.days(pair,col) = runInduction(d0Rates(col), eta, p4, false);
    end

    % Matched control: same pair and highest d0, with only the
    % exponential attenuation of effector-mediated killing removed.
    if ~study.usedPriorEndpoints
        study.controlDays(pair) = runInduction(d0Rates(end), eta, p4, true);
    end

    study.completed = pair;
    if pair == 1 || mod(pair, 10) == 0 || pair == nPairs
        saveCheckpoint(checkpoint, study);
        fprintf('Completed %d of %d pairs.\n', pair, nPairs);
    end
end

% A finite day records clearance. NaN records persistence to day 365.
clear21 = ~isnan(study.days);
clear11 = clear21(:,1:2:end);

% Count changes between consecutive d0 rates for each pair.
% Two or more changes constitute a reversal in binary clearance status.
changes21 = sum(clear21(:,2:end) ~= clear21(:,1:end-1), 2);
changes11 = sum(clear11(:,2:end) ~= clear11(:,1:end-1), 2);

study.byRate = table(d0Rates(:), sum(clear21,1).', ...
    'VariableNames', {'DC_production_cells_per_day','Pairs_reaching_clearance'});

study.byGrid = table([11; 21], ...
    [nnz(changes11 == 0); nnz(changes21 == 0)], ...
    [nnz(changes11 == 1); nnz(changes21 == 1)], ...
    [nnz(changes11 >= 2); nnz(changes21 >= 2)], ...
    'VariableNames', {'Number_of_rates','Pairs_with_no_change', ...
                      'Pairs_with_one_change','Pairs_with_a_reversal'});

persistentHigh = ~clear21(:,end);
restored = persistentHigh & ~isnan(study.controlDays);

fprintf('\n--- RESULTS TO REPORT ---\n');
disp(study.byRate)
disp(study.byGrid)
fprintf('Clearance at lower d0 and persistence at upper d0: %d/%d pairs.\n', ...
        nnz(clear21(:,1) & persistentHigh), nPairs);
fprintf('Pairs with a reversal detected only with 21 rates: %d/%d.\n', ...
        nnz(changes21 >= 2 & changes11 < 2), nPairs);
fprintf('At upper d0, removing attenuation restored clearance in %d of %d persistent pairs.\n', ...
        nnz(restored), nnz(persistentHigh));

saveCheckpoint(checkpoint, study);
fprintf('Full results saved in %s\n', checkpoint);
end


function day = runInduction(d0, eta, p4, removeAttenuation)
% Six weekly two-hour MMC instillations. Stop at the first downward
% crossing of one tumor cell, or at day 365 if clearance does not occur.

D0 = d0 / 0.347;
R0 = eta * D0 / 0.72;
E0 = 9.12 * D0 / (0.2 + p4 * R0);

% Integrate log(T) to resolve the one-cell threshold accurately.
% D, E and R are scaled only for numerical integration.
y = [log(5e7); D0/1e4; E0/1e5; R0/1e3];

pulseStarts = 0:7:35;
edges = sort([pulseStarts, pulseStarts + 2/24, 365]);
mu1 = 21.05;
Mstart = 0;
day = NaN;

options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, ...
                 'Events', @oneCellEvent);

for segment = 1:(numel(edges) - 1)
    t0 = edges(segment);
    t1 = edges(segment + 1);

    % Exact drug concentration on each constant-input interval.
    inputRate = 28740 * any(t0 == pulseStarts);
    plateau = inputRate / mu1;
    drug = @(t) plateau + (Mstart - plateau) .* exp(-mu1 .* (t - t0));

    rhs = @(t,state) cellDynamics(state, drug(t), d0, eta, p4, ...
                                   removeAttenuation);
    [t, solution, eventTimes] = ode15s(rhs, [t0 t1], y, options);

    if ~isempty(eventTimes)
        day = eventTimes(1);
        return
    end

    assert(t(end) >= t1 - 1e-9, ...
           'Solver stopped early at d0=%.8g, eta=%.8g, p4=%.8g.', ...
           d0, eta, p4);

    y = solution(end,:).';
    Mstart = drug(t1);
end
end


function dy = cellDynamics(y, M, d0, eta, p4, removeAttenuation)
T = exp(y(1));
D = y(2) * 1e4;
E = y(3) * 1e5;
R = y(4) * 1e3;

drugFraction = M / (M + 75);
complement = 75 / (M + 75);

if removeAttenuation
    attenuation = 1;
else
    attenuation = exp(-(T/1e9) * R * complement);
end

dLogT = 0.023 * (1 - T/1e9) * complement ...
        - 2.3 * drugFraction - 3.7e-6 * E * attenuation;
dD = d0 - 0.347 * D + 5.2 * 2.3 * T * drugFraction * (1 - D/1e5);
dE = 9.12 * D - 0.2 * E - p4 * R * E;
dR = eta * D * complement - 0.72 * R - 0.0125 * R * drugFraction;

dy = [dLogT; dD/1e4; dE/1e5; dR/1e3];
end


function [value, isterminal, direction] = oneCellEvent(~, y)
value = y(1);       % log(T) = 0 when T = 1 cell
isterminal = 1;
direction = -1;
end


function saveCheckpoint(filename, study)
% Preserve the last complete checkpoint until the new one is written.
temporary = [tempname(fileparts(filename)), '.mat'];
save(temporary, 'study');
[ok, message] = movefile(temporary, filename, 'f');
if ~ok
    error('Could not save checkpoint: %s', message);
end
end
