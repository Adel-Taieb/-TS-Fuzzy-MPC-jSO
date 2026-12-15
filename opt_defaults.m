function o = opt_defaults(o)
%OPT_DEFAULTS  Fill missing optimiser options (shared by all optimisers for a fair comparison).
d = struct( ...
    'N',        40, ...      % (initial) population size
    'maxNFE',   2000, ...    % function-evaluation budget (primary stopping rule)
    'tmax',     inf, ...     % wall-clock budget [s] (real-time stopping rule)
    'X0',       [], ...      % warm-start individuals (rows)
    'ftol',     -inf, ...    % stop when best <= ftol
    'w_max',    0.9, 'w_min', 0.4, 'c1', 2, 'c2', 2, ...   % PSO
    'beta',     1.5, 'alpha', 1.3, 'pa', 0.25, ...         % CS / PSOCS
    'delta',    0.8, 'delta_end', 0.2, ...                 % PSOCS weight (start/end)
    'Nmin',     6, 'H', 6, 'arate', 2.6, ...               % L-SHADE
    'elite',    0.2, ...     % fraction of population updated by the PSOCS rule
    'obl',      true, 'stagGen', 8);                       % opposition-based learning
fn = fieldnames(d);
for i = 1:numel(fn)
    if ~isfield(o, fn{i}) || (isempty(o.(fn{i})) && ~strcmp(fn{i},'X0'))
        o.(fn{i}) = d.(fn{i});
    end
end
end
