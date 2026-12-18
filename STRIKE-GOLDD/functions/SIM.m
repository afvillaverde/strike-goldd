%--------------------------------------------------------------------------
% Function that analyses the identifiability and observability of
% nonlinear models with an implementation of the method presented in: 
% Castro, M., and De Boer, R.J. "Testing structural identifiability by a 
% simple scaling method." PLoS Comput Biol 16(11): e1008248..
%--------------------------------------------------------------------------

function SIM(modelname,opts,prev_ident_pars,nmf)

%==========================================================================
% Load model:

% Convert model to multi-experiment form (Optional):
if opts.multiexp == 1
    ME_analysis(modelname,opts);
    modelname=strcat(modelname,'_',num2str(opts.multiexp_numexp),'Exp');
end

load(modelname)  %#ok<LOAD> 
fprintf('\n Analyzing the %s model with the SIM algorithm...\n',modelname);

timeSIM=tic;
%==========================================================================
% Initialize variables:
identifiables  = [];       % identifiable parameters.
nonidentif     = [];       % unidentifiable parameters.
obs_states     = [];       % observable states.
unobs_states   = [];       % unobservable states.
obs_inputs     = [];       % observable inputs.
unobs_inputs   = [];       % unobservable inputs.
% lastrank       = NaN;
% unidflag       = 0;
% isFISPO        = 0;
    
% ==========================================================================
% Remove parameters that have already been classified as identifiable:
if exist('prev_ident_pars','var') == 1
    for np=1:numel(prev_ident_pars)
        [~, original_index] = ismember(prev_ident_pars(np),p); 
        p(original_index)=[];                
    end
end
    
%==========================================================================
% Dimensions of the problem: 
m    = numel(h); % number of outputs 
n    = numel(x); % number of states
q    = numel(p); % number of unknown parameters

if size(h,2)>size(h,1),h=h.';end
if size(x,2)>size(x,1),x=x.';end
if size(p,2)>size(p,1),p=p.';end
if exist('w','var')
    nw = numel(w); % number of unknown inputs
else 
    nw = 0;
    w = [];
end
if exist('u','var')
    nu = numel(u); % number of known inputs
else 
    nu = 0;
    u = [];
end

fprintf('\n >>> The model contains:\n %d states:\n %s',n,char(x));
fprintf('\n %d outputs:\n %s',m,char(h));
fprintf('\n %d known inputs:\n %s',nu,char(u));
fprintf('\n %d unknown inputs:\n %s',nw,char(w));
fprintf('\n %d parameters:\n %s',q,char(p));


%==========================================================================
% Check which states are directly measured, if any: 
saidas     = cell(m,1);
ismeasured = zeros(1,n); 
for i=1:m
    saidas{i} = char(h(i));
end
for i=1:n
    ismeasured(i) = sum(strcmp(char(x(i)),saidas));
end

meas_x_indices = find(ismeasured);       % indices of the measured states
unmeas_x_indices = find((1-ismeasured)); % indices of the unmeasured states
meas_x = x(meas_x_indices);              % names of the measured states

%==================================================================
% Scaling factors
% Scaling factors are real and nonzero; their sign is not fixed (a negative
% scaling, e.g. u^2 = 1 -> u = -1 or 1, is allowed).
scaling_params = arrayfun(@(i) sym(['u_p' num2str(i)], 'real'), 1:q, 'UniformOutput', false);
scaling_states = arrayfun(@(i) sym(['u_x' num2str(i)], 'real'), unmeas_x_indices, 'UniformOutput', false);
cellfun(@(s) assumeAlso(s ~= 0), [scaling_params, scaling_states]);

% Parameter scaling: u_pi * parameter
p_scaled = cell(q, 1);
for i = 1:q
    p_scaled{i} = scaling_params{i} * p(i);
end

% Scaling of unmeasured states: u_xi * state
x_scaled = x;
for i = 1:length(unmeas_x_indices)
    idx = unmeas_x_indices(i);
    x_scaled = subs(x_scaled, x(idx), scaling_states{i} * x(idx));
end

%==========================================================================
% Expand system equations and separate into summands
fexpand = expand(f);           % Expand products and remove parentheses
f_terms = cell(size(fexpand)); % Cell array to store individual terms

% Separate the summands in each component as functionally independent terms.
% Summands with the same dependence on states/inputs (i.e. summands that
% differ only in their parameter factors) are not functionally independent;
% they are grouped into one term, so that they end up in the same
% invariance equation.
func_vars = [x(:); u(:); w(:)];
for i = 1:length(fexpand)
    f_terms{i} = split_terms_abs(fexpand(i), func_vars);
end

f_terms2 = f_terms; % Duplicate array for substitutions of parameters and unmeasured states
                    % and division by scaling factors in unmeasured states equations

for i=1:length(f_terms)
    for j=1:length(f_terms{i})
        f_terms{i}{j}=str2sym(f_terms{i}{j});
        idx_in_unmeas = find(unmeas_x_indices == i);
        if ~isempty(idx_in_unmeas)
            f_terms2{i}{j} = (f_terms{i}{j}) / scaling_states(idx_in_unmeas);
        end
    end  
end

% Substitute parameters and unmeasured states with their scaled versions
p_scaled_vec = vertcat(p_scaled{:});  % Convert cell array into a symbolic column vector
for i = 1:length(f_terms2)
    for j=1:length(f_terms2{i})
        if ischar(f_terms2{i}{j})
            f_terms2{i}{j} = str2sym(f_terms2{i}{j});
        end
        term = sym(f_terms2{i}{j});
        vars_in_term = symvar(term);
        % Substitute parameters 
        if any(ismember(vars_in_term, p))
            term = subs((term), p, p_scaled_vec);
        end
        % Substitute unmeasured states
        if any(ismember(vars_in_term, x(unmeas_x_indices)))
            term = subs((term), x(unmeas_x_indices), x_scaled(unmeas_x_indices));
        end
        f_terms2{i}{j} = term; 
    end
end

%==========================================================================
% Generate scaling equations from original and scaled terms
n=0;
scaling_eqs_storage = {};  % Cell to store all generated equations
for i = 1:numel(f_terms)
    for j = 1:numel(f_terms2{i})
        n=n+1;
        orig_term = f_terms{i}{j};
        scaled_term = f_terms2{i}{j};
        scaling_eqs = (orig_term) == scaled_term;
        scaling_eqs_storage{n} = scaling_eqs;
    end
end

%==========================================================================
% Simplify system equations by removing common factors
scaling_simplified_storage={};
for i=1:numel(scaling_eqs_storage)
    eq=scaling_eqs_storage{i};
    eq_str = string(eq);   
    parts = strsplit(eq_str, '==');
    lhs = str2sym(parts(1)); 
    rhs = str2sym(parts(2)); 
    if isequal(lhs,rhs)
        eq_simpl=(lhs/rhs == rhs/lhs);
    else
        [num_lhs, den_lhs] = numden(lhs);
        [num_rhs, den_rhs] = numden(rhs);
        new_lhs = num_lhs * den_rhs;
        new_rhs = num_rhs * den_lhs;
        eq2= (new_lhs == new_rhs);
        eq_simpl = eq2;   % default, in case there are no common factors
        lhs_fact = factor(new_lhs);
        rhs_fact = factor(new_rhs);
        while true         
            % Find common factors
            factores_comunes = intersect(lhs_fact, rhs_fact);
            if isempty(factores_comunes)
                break;
            end
            divisor = prod(factores_comunes);
            % Divide both sides of the equation by the common factor
            new_lhs= new_lhs/divisor;
            new_rhs= new_rhs/divisor;
            eq_simpl = (new_lhs == new_rhs);
            lhs_fact = factor(new_lhs);
            rhs_fact = factor(new_rhs);
        end
    end 
    scaling_simplified_storage{i} = eq_simpl;
end

%==========================================================================
% Substitute measured states with 1 to avoid redundancy
vars = [scaling_params, scaling_states];
vars_sym = [vars{:}];
% Each invariance equation must hold for ALL values of the states and
% inputs, not only for x_measured = 1. So instead of substituting the
% measured states by 1, the equation is split into the equations obtained
% by setting to zero its coefficients w.r.t. states and inputs.
indep_vars = [x(:); u(:); w(:)];
ecuaciones_importantes = sym([]);
for i = 1:numel(scaling_simplified_storage)
    eq_str = string(scaling_simplified_storage{i});
    parts  = strsplit(eq_str, '==');
    if numel(parts) < 2
        continue;
    end
    diff_expr = str2sym(parts(1)) - str2sym(parts(2));
    new_eqs = coefficient_equations(diff_expr, indep_vars, vars_sym);
    ecuaciones_importantes = [ecuaciones_importantes, new_eqs]; %#ok<AGROW>
end

% Separate equations into two groups: 
% ec_impor   → equations of standard (algebraic) type
% ec_imporc  → equations involving more complex terms (exponentials, logs, trigonometric functions, etc.)
ec_impor = {};
ec_imporc = {};

for i=1:numel(ecuaciones_importantes)
    eq=ecuaciones_importantes(i);
    eq_str = string(eq);   
    parts = strsplit(eq_str, '==');
    lhs = str2sym(parts(1)); 
    rhs = str2sym(parts(2)); 
    es= simplify(lhs-rhs);
   
    if ~isequal(char(es), '0')
        % Equations with exponential, logarithmic, or trigonometric functions
         if has(rewrite(es,'exp'), 'exp') ||... 
             has(rewrite(es,'exp'), 'log') ||... 
             has(rewrite(es,'exp'), 'sin') ||... 
             has(rewrite(es,'exp'), 'cos') ||...
             has(rewrite(es,'exp'), 'tan') ||...
             has(rewrite(es,'exp'), 'asin') ||...
             has(rewrite(es,'exp'), 'acos') ||...
             has(rewrite(es,'exp'), 'atan')
            ec_imporc{end+1} = ecuaciones_importantes(i);
         else
            ec_impor{end+1} = ecuaciones_importantes(i);
         end 
    end
end

%==========================================================================
% Classification by solving the system of invariance equations.
% solve() with 'ReturnConditions' returns, for each scaling factor, its
% value in every solution branch, plus the free parameters of the solution
% family (sol.parameters) and the conditions of each branch.
%  - Model parameters are assumed real and nonzero. Branches whose conditions
%    impose a special relation among the parameters (an equality that does
%    not involve the free parameters of the family) are non-generic: they
%    are not used for the main (generic) result, but each one is classified
%    and reported separately, because on that relation the model can have an
%    additional symmetry. No numerical values are used.
%  - A scaling factor that depends on a free parameter of the family is
%    free  -> unidentifiable parameter / unobservable state.
%  - Otherwise it is fixed (equal to 1, or to a finite set of values)
%    -> identifiable parameter / observable state.
all_eqs = [ec_impor, ec_imporc];
%disp(all_eqs)
[free_scaling, not_one, solve_ok, special] = classify_by_solve(all_eqs, vars_sym, p);
if ~solve_ok
    % No usable solution from solve(): nothing is classified.
    fprintf('\n >>> solve() could not return an explicit solution of the invariance equations.\n');
    fprintf('     Parameters and states could not be classified.\n');
else
    % Parameters
    for i = 1:length(scaling_params)
        ovar = p(i);
        if ~free_scaling(i)
            identifiables{end+1} = ovar; %#ok<AGROW>
        elseif any(has(f, ovar))
            nonidentif{end+1} = ovar; %#ok<AGROW>
        end
    end

    % Unmeasured states
    for n = 1:numel(unmeas_x_indices)
        ovar = x(unmeas_x_indices(n));
        if ~free_scaling(q + n)
            obs_states{end+1} = ovar; %#ok<AGROW>
        else
            unobs_states{end+1} = ovar; %#ok<AGROW>
        end
    end
end

% Scaling factors that are fixed but can take values other than 1
% (only locally identifiable/observable; printed in the results summary)
loc          = not_one(:) & ~free_scaling(:);
local_pars   = p(loc(1:q));
local_states = x(unmeas_x_indices(loc(q+1:end)));
local_pars   = local_pars(:).';  local_states = local_states(:).';

% Non-generic cases: special relations among the parameters for which the
% classification differs from the generic one (possible extra symmetry).
all_names = [p(:); x(unmeas_x_indices(:))];
for s_i = 1:numel(special)
    fprintf('\n >>> Special (non-generic) case:  %s\n', char(special(s_i).cond));
    fr = special(s_i).free(:);
    id_s  = all_names(1:q);                 id_s  = id_s(~fr(1:q));
    nid_s = all_names(1:q);                 nid_s = nid_s(fr(1:q));
    uo_s  = all_names(q+1:end);             uo_s  = uo_s(fr(q+1:end));
    if ~isempty(id_s),  fprintf('     identifiable parameters:   %s\n', char(id_s.'));  end
    if ~isempty(nid_s), fprintf('     unidentifiable parameters: %s\n', char(nid_s.')); end
    if ~isempty(uo_s),  fprintf('     unobservable states:       %s\n', char(uo_s.'));  end
end

%==========================================================================
% ------------------------ 
%        RESULTS
% ------------------------
fprintf('\n\n ------------------------ \n');
fprintf(' >>> RESULTS SUMMARY:\n');
fprintf(' ------------------------ \n');

fprintf('\n >>> NOTE THAT THE SIM ALGORITHM PROVIDES A NECESSARY BUT NOT SUFFICIENT CONDITION FOR IDENTIFIABILITY AND OBSERVABILITY.');
fprintf('\n     THEREFORE, CLAIMS ABOUT IDENTIFIABILITY OR OBSERVABILITY SHOULD BE TAKEN ONLY AS POSSIBILITIES, NOT GUARANTEES.\n');

	if numel(identifiables) == numel(p)
		fprintf('\n >>> The model is structurally identifiable:');
		if numel(identifiables)>0, fprintf('\n     All its parameters are structurally identifiable:\n      %s \n',strjoin(cellfun(@char, identifiables, 'UniformOutput', false), ', ')); end; print_local(local_pars, 'identifiable');
        if numel(obs_states) == numel(x) && numel(obs_states)>0,fprintf('\n     All its unknown inputs are observable.'); end
	else    
			fprintf('\n >>> The model is structurally unidentifiable.');
            if numel(identifiables)>0, fprintf('\n >>> These parameters are identifiable:\n      %s \n',strjoin(cellfun(@char, identifiables, 'UniformOutput', false), ', ')); end; print_local(local_pars, 'identifiable');
            if numel(nonidentif)>0,fprintf('\n >>> These parameters are unidentifiable:\n      %s \n',strjoin(cellfun(@char, nonidentif, 'UniformOutput', false), ', ')); end 
    end
		
	if numel(obs_states)>0 && numel(obs_states) ~= numel(x), fprintf('\n >>> These states are observable (and their initial conditions, if considered unknown, are identifiable):\n      %s ',strjoin(cellfun(@char, obs_states, 'UniformOutput', false), ', ')); end; print_local(local_states, 'observable'); 
	if numel(unobs_states)>0, fprintf('\n >>> These states are unobservable (and their initial conditions, if considered unknown, are unidentifiable):\n      %s ',strjoin(cellfun(@char, unobs_states, 'UniformOutput', false), ', ')); end
  
    if numel(meas_x)>0,        fprintf('\n >>> These states are directly measured:\n      %s ',char(meas_x)); end
	if numel(obs_inputs)>0,    fprintf('\n >>> These unmeasured inputs are observable:\n      %s ',char(obs_inputs)); end
	if numel(unobs_inputs)>0,  fprintf('\n >>> These unmeasured inputs are unobservable:\n      %s ',char(unobs_inputs)); end
	if numel(u)>0,             fprintf('\n >>> These inputs are known:\n      %s ',char(u)); end
    
%==========================================================================
% Execution time
totaltime = toc(timeSIM);
fprintf('\n Total execution time: %d \n\n',totaltime);

%==========================================================================
% Save results:
resultsname = sprintf('id_results_%s_%s',modelname,date);   
fullresultsname = strcat(nmf,filesep,'results',filesep,resultsname);
save(fullresultsname);


end

%==========================================================================
% Local function: turn "expr == 0 for all states/inputs" into equations
% on the coefficients of expr with respect to those variables.
function eqs = coefficient_equations(expr, indep_vars, scale_vars)
    [N, ~] = numden(simplify(expr));
    N = expand(N);
    eqs = sym([]);
    if isequal(N, sym(0))
        return;
    end
    v = intersect(symvar(N), indep_vars);
    if isempty(v)
        eqs = (N == 0);
        return;
    end
    % Non-polynomial sub-expressions of the states/inputs (non-integer
    % powers, exp, log, sin, ...) are replaced by auxiliary symbols. They are
    % functionally independent of the states, so the identity must hold
    % coefficient by coefficient in the states AND in these auxiliary
    % symbols. (No numerical values are used.)
    atoms = nonpoly_atoms(N, v);
    if ~isempty(atoms)
        aux = sym('SIMaux', [1 numel(atoms)]);
        N   = expand(subs(N, atoms, aux));
        v   = [v(:).', aux];
        v   = intersect(symvar(N), v);
    end
    try
        % Every coefficient w.r.t. states/inputs/auxiliary symbols must vanish
        c = coeffs(N, v);
    catch
        % Could not separate coefficients: keep the whole equation
        c = N;
    end
    c = c(~arrayfun(@(ci) isequal(ci, sym(0)), c));
    % Remove factors that contain no scaling factor (parameters, numbers).
    % Parameters are nonzero, so a factor that depends only on parameters
    % cannot be zero and is divided out; only the factors that contain
    % scaling factors remain. Otherwise solve() also returns degenerate
    % branches (parameter = 0) and the classification fails.
    c_red = sym([]);
    for k = 1:numel(c)
        facs = factor(c(k));
        keep = sym(1);
        for j = 1:numel(facs)
            if any(ismember(symvar(facs(j)), scale_vars))
                keep = keep * facs(j);
            end
        end
        if ~isequal(keep, sym(1))
            c_red(end+1) = keep; %#ok<AGROW>
        end
    end
    c = c_red;
    if ~isempty(c)
        eqs = (c == 0);
        eqs = eqs(:).';
    end
end

%==========================================================================
% Local function: non-polynomial sub-expressions of expr that contain
% any of the variables v: non-integer or negative powers, and functions
% such as exp, log or trigonometric functions of the states/inputs.
function atoms = nonpoly_atoms(expr, v)
    atoms = sym([]);
    atoms = collect_atoms(expr, v, atoms);
end

function atoms = collect_atoms(e, v, atoms)
    if isempty(intersect(symvar(e), v)) || isSymType(e, 'variable')
        return;                                   % no state / a plain state
    end
    if isSymType(e, 'plus') || isSymType(e, 'times')
        ch = children(e);
        if ~iscell(ch), ch = num2cell(ch); end
        for k = 1:numel(ch)
            atoms = collect_atoms(ch{k}, v, atoms);
        end
        return;
    end
    if isSymType(e, 'power')
        ch = children(e);
        if ~iscell(ch), ch = num2cell(ch); end
        base = ch{1}; ex = ch{2};
        is_nat = isempty(symvar(ex)) && isAlways(ex >= 0, 'Unknown', 'false') ...
                 && isAlways(floor(ex) == ex, 'Unknown', 'false');
        if is_nat
            atoms = collect_atoms(base, v, atoms);   % polynomial power
            return;
        end
    end
    % Any other node containing the states (non-integer power, exp, ...)
    for k = 1:numel(atoms)
        if isequal(atoms(k), e)
            return;
        end
    end
    atoms(end+1) = e;
end

%==========================================================================
% Local function: classification by solving the invariance equations.
%   free(k)    : true if scaling factor k varies along the solution family
%   not_one(k) : true if scaling factor k is fixed but some generic branch
%                gives a value other than 1 (only local identifiability)
%   ok         : false if solve() gave no usable solution
function [free, not_one, ok, special] = classify_by_solve(eq_cells, scale_vars, model_pars)
    nv      = numel(scale_vars);
    free    = false(1, nv);
    not_one = false(1, nv);
    ok      = true;
    special = struct('cond', {}, 'free', {});
    if isempty(eq_cells)
        free = true(1, nv);
        return;
    end
    eqs = [eq_cells{:}];
    % Model parameters are real and nonzero (no sign is imposed): with this
    % assumption solve() does not create branches in which a parameter is
    % zero. The assumption is removed afterwards.
    model_pars = model_pars(:).';
    assume(model_pars, 'real'); arrayfun(@(v) assumeAlso(v ~= 0), model_pars);
    cleanup = onCleanup(@() assume(model_pars, 'clear')); %#ok<NASGU>
    sol = solve(eqs, scale_vars, 'ReturnConditions', true);

    names = arrayfun(@char, scale_vars, 'UniformOutput', false);
    if ~isfield(sol, names{1}) || isempty(sol.(names{1}))
        ok = false;
        return;
    end
    nb   = numel(sol.(names{1}));
    zpar = sol.parameters;

    % ---- separate non-generic branches: branches whose condition imposes a
    %      special relation among the model parameters, i.e. an equation
    %      that contains no free parameter of the solution family. They are
    %      left out of the generic result and classified separately.
    keep     = true(nb, 1);
    relation = cell(nb, 1);
    for b = 1:nb
        parts = conj_parts(sol.conditions(b));
        rel   = sym([]);
        for j = 1:numel(parts)
            pj = parts(j);
            if isSymType(pj, 'eq') && ~isempty(symvar(pj)) && ...
                    isempty(intersect(symvar(pj), zpar))
                keep(b) = false;
                rel(end+1) = pj; %#ok<AGROW>
            elseif isempty(symvar(pj)) && ~isAlways(pj, 'Unknown', 'true')
                keep(b) = false;                  % condition is 'false'
                rel = sym([]);
                break;
            end
        end
        relation{b} = rel;
    end

    % ---- classify each non-generic branch on its own
    for b = find(~keep).'
        if isempty(relation{b})
            continue;                             % impossible branch
        end
        fr = false(1, nv);
        for k = 1:nv
            vk = sol.(names{k})(b);
            fr(k) = ~isempty(zpar) && ~isempty(intersect(symvar(vk), zpar));
        end
        cond_b = relation{b}(1);
        for j = 2:numel(relation{b})
            cond_b = cond_b & relation{b}(j);
        end
        special(end+1) = struct('cond', cond_b, 'free', fr); %#ok<AGROW>
    end
    if ~any(keep)
        ok = false;
        return;
    end

    %fprintf('\n >>> Solution of the invariance equations (generic branches):\n');
    for k = 1:nv
        vals_k = sol.(names{k});
        vals_k = vals_k(keep);
        %fprintf('     %s = %s\n', names{k}, char(vals_k.'));
        if ~isempty(zpar) && ~isempty(intersect(symvar(vals_k), zpar))
            free(k) = true;                       % depends on the family
        elseif ~all(isAlways(vals_k == 1, 'Unknown', 'false'))
            not_one(k) = true;                    % fixed, but not only 1
        end
    end
    if ~isempty(zpar)
        %fprintf('     free parameters of the solution family: %s\n', char(zpar));
    end
end

%==========================================================================
% Local function: split a condition "A & B & C" into its parts.
function parts = conj_parts(c)
    if isSymType(c, 'and')
        ch = children(c);
        if ~iscell(ch), ch = num2cell(ch); end
        parts = sym([]);
        for k = 1:numel(ch)
            parts = [parts, conj_parts(ch{k})]; %#ok<AGROW>
        end
    else
        parts = c;
    end
end

%==========================================================================
% Local function: print the parameters/states that are only locally
% identifiable/observable (their scaling factor takes a finite set of
% values, e.g. 1 and -1), right after the identifiable/observable ones.
function print_local(vars, what)
    if ~isempty(vars)
        names = arrayfun(@char, vars, 'UniformOutput', false);
        fprintf('\n     Only locally(Discrete Symmetry):\n      %s  \n ',strjoin(names, ', '));
    end
end
