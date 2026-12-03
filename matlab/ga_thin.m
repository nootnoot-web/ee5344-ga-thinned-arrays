function [best, conv] = ga_thin(costfun, nb, npop, ngen, pmut)
% binary GA for thinning (1 = element on), same idea as the linear thinning HW
% returns the best bits and the best cost at each generation
pop = rand(npop, nb) > 0.3;     % start with about 70% of elements on
pop(:, 1) = true;               % keep the element next to the center on
cost = zeros(npop, 1); conv = zeros(1, ngen);
for g = 1:ngen
    for p = 1:npop
        cost(p) = costfun(pop(p, :));
    end
    [cost, idx] = sort(cost); pop = pop(idx, :);
    conv(g) = cost(1);
    if g == ngen, break; end
    newpop = pop(1:2, :);       % keep the 2 best as is
    while size(newpop, 1) < npop
        a = min(randi(npop, 1, 2)); b = min(randi(npop, 1, 2));   % tournament picks
        cp = randi(nb - 1);
        child = [pop(a, 1:cp) pop(b, cp+1:end)];                 % single point crossover
        flip = rand(1, nb) < pmut; child(flip) = ~child(flip);   % mutation
        child(1) = true;
        newpop(end+1, :) = child; %#ok<AGROW>
    end
    pop = newpop;
end
best = pop(1, :);
end
