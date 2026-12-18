function terms_abs = split_terms_abs(eq, func_vars)
% Split a (scalar) symbolic expression into functionally independent terms.
%
% Summands that share the same functional part (the same dependence on the
% states / inputs) are NOT functionally independent, so they are grouped
% into a single term: summands that differ only in their parameter factors
% become one term, and all summands that do not depend on the states /
% inputs (constant terms) become one term.
%
% Inputs:
%   eq        : symbolic scalar expression (one component of f)
%   func_vars : symbolic vector of non-parameter variables (states, known
%               inputs, unknown inputs). A factor that contains none of
%               these is considered a "parameter" factor.
% Output:
%   terms_abs : cell array of char, one entry per functionally independent
%               term (each one is a sum of the summands that were grouped).

    if nargin < 2
        func_vars = sym([]);
    end
    func_vars = func_vars(:);

    eq = expand(eq);

    % Get the summands of the expression
    if isSymType(eq, 'plus')
        summands = children(eq);
        if ~iscell(summands)
            summands = num2cell(summands);
        end
    else
        summands = {eq};
    end

    % Group summands by their functional part
    group_func  = {};   % functional part of each group
    group_terms = {};   % summed expression of each group
    for k = 1:numel(summands)
        s  = summands{k};
        fp = functional_part(s, func_vars);
        found = false;
        for g = 1:numel(group_func)
            if isequal(simplify(fp - group_func{g}), sym(0))
                group_terms{g} = group_terms{g} + s;
                found = true;
                break;
            end
        end
        if ~found
            group_func{end+1}  = fp; %#ok<AGROW>
            group_terms{end+1} = s;  %#ok<AGROW>
        end
    end

    % Return as char (the rest of SIM expects strings here)
    terms_abs = cell(1, numel(group_terms));
    for g = 1:numel(group_terms)
        terms_abs{g} = char(group_terms{g});
    end
end

%--------------------------------------------------------------------------
function fp = functional_part(term, func_vars)
% Product of the factors of 'term' that depend on states/inputs.
% Factors that depend only on parameters (or are numbers) are dropped.
    [N, D] = numden(term);
    fp = keep_functional(N, func_vars) / keep_functional(D, func_vars);
end

function out = keep_functional(expr, func_vars)
    out = sym(1);
    try
        facs = factor(expr);
    catch
        facs = expr;
    end
    for i = 1:numel(facs)
        v = symvar(facs(i));
        if ~isempty(v) && ~isempty(func_vars) && any(ismember(v, func_vars))
            out = out * facs(i);
        end
    end
end
