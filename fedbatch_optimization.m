% Phase B (v6): Fed-Batch Optimization with glucose and DO constraints
% Baselines (all judged by the SAME penalized objective): best constant feed and best
% exponential feed. Stricter DO penalty. DOmin sweep on by default. Saves figures.
% Base MATLAB only (fminsearch); no toolbox needed. Requires R2018b+ (yline).
% States: [X S P DO V]  (g/L, g/L, g/L, mg/L, L)
clear; clc; close all;

%% 1. Parameters
p.mu_max = 0.5;    % 1/h
p.Ks     = 0.1;    % g/L
p.Ki     = 50;     % g/L, substrate inhibition
p.Ko     = 0.2;    % mg/L, oxygen half-saturation
p.Yxs    = 0.5;    % g X / g S
p.Yxo    = 1.0;    % g X / g O2
p.m_s    = 0.02;   % g S / (g X h), maintenance
p.alpha  = 0.3;    % g P / g X, growth-associated
p.beta   = 0.01;   % g P / (g X h), non-growth-associated
p.kLa    = 400;    % 1/h
p.DOsat  = 7;      % mg/L
p.Sf     = 300;    % g/L, feed glucose concentration

% Process settings
p.V0   = 5;        % L
p.Vmax = 10;       % L
p.tf   = 24;       % h
p.N    = 10;       % feed intervals
p.Fmax = 1.0;      % L/h
p.tol  = struct('rel',1e-6,'abs',1e-8);       % accurate tolerances (final runs, plots)
p.tolFast = struct('rel',1e-4,'abs',1e-6);    % loose tolerances (used inside the search)

% Constraints (enforced as penalties)
p.Smax  = 20;      % g/L, upper limit on glucose
p.DOmin = 1;       % mg/L, lower limit on dissolved oxygen
p.wS    = 20;      % penalty weights (raise if constraints are still violated)
p.wDO   = 300;     % raised from 50 so DO stays close to DOmin

nStarts    = 3;       % use 1 for quick tests, 3 for final results
runDOsweep = true;    % DOmin trade-off curve (adds a few minutes); set false to skip

y0 = [0.5; 5; 0; p.DOsat; p.V0];
dt = p.tf/p.N;

%% 2. Reference runs
F_batch = zeros(p.N,1);
F_const = (0.8*(p.Vmax-p.V0)/p.tf) * ones(p.N,1);
[tB,yB] = simulate(F_batch, y0, p);
[tC,yC] = simulate(F_const, y0, p);
fprintf('Batch:          total product = %.2f g\n', yB(end,3)*yB(end,5));
fprintf('Constant feed (unconstrained, 0.8x volume): total product = %.2f g\n', yC(end,3)*yC(end,5));
fprintf('  -> max S = %.1f g/L | min DO = %.2f mg/L (violates constraints)\n', max(yC(:,2)), min(yC(:,4)));

% Fair baseline: best constant feed judged by the same penalized objective
Fc_feas = bestConstantFeed(y0, p);
F_feas  = Fc_feas*ones(p.N,1);
[tF,yF] = simulate(F_feas, y0, p);
fprintf('Best constant feed under penalized objective (%.3f L/h): total product = %.2f g | max S = %.1f g/L | min DO = %.2f mg/L\n', ...
        Fc_feas, yF(end,3)*yF(end,5), max(yF(:,2)), min(yF(:,4)));

% Industry-standard baseline: exponential feed F(t) = F0*exp(g*t), two parameters
[F_exp, expPar] = bestExponentialFeed(y0, p);
[tE,yE] = simulate(F_exp, y0, p);
fprintf('Best exponential feed (F0 = %.4f L/h, g = %.3f 1/h): total product = %.2f g | max S = %.1f g/L | min DO = %.2f mg/L\n', ...
        expPar(1), expPar(2), yE(end,3)*yE(end,5), max(yE(:,2)), min(yE(:,4)));

%% 3. Optimize feed profile (constrained)
rng(1);
tic;
Fopt = optimizeFeed(y0, p, nStarts);
fprintf('Optimization time: %.1f s\n', toc);
[tO,yO] = simulate(Fopt, y0, p);               % final run at accurate tolerances

fprintf('\nOptimized: total product = %.2f g | max S = %.1f g/L | min DO = %.2f mg/L\n', ...
        yO(end,3)*yO(end,5), max(yO(:,2)), min(yO(:,4)));
fprintf('Total feed volume = %.2f L (limit %.2f L)\n', sum(Fopt)*dt, p.Vmax-p.V0);
fprintf('Gain over best constant feed:    %+.1f %%\n', ...
        100*(yO(end,3)*yO(end,5)/(yF(end,3)*yF(end,5)) - 1));
fprintf('Gain over best exponential feed: %+.1f %%\n', ...
        100*(yO(end,3)*yO(end,5)/(yE(end,3)*yE(end,5)) - 1));

%% 4. Plots
fig1 = figure('Position',[100 100 900 750]);
subplot(4,1,1);
plot(tB,yB(:,1),'k:','LineWidth',1.5); hold on;
plot(tC,yC(:,1),'b--','LineWidth',1.5);
plot(tF,yF(:,1),'g-.','LineWidth',1.5);
plot(tE,yE(:,1),'-','Color',[0.85 0.45 0],'LineWidth',1.5);
plot(tO,yO(:,1),'r-','LineWidth',2);
ylabel('Biomass X (g/L)'); xlim([0 p.tf]);
legend('Batch','Const. feed (ignores limits)','Best const. feed','Best exp. feed','Optimized','Location','northwest');
title('Fed-batch optimization (constrained)'); grid on;

subplot(4,1,2);
plot(tO,yO(:,2),'r-','LineWidth',2); hold on;
yline(sqrt(p.Ks*p.Ki),'--k','S* (max \mu)');
yline(p.Smax,'--b','S_{max}');
ylabel('Glucose S (g/L)'); xlim([0 p.tf]); grid on;

subplot(4,1,3);
plot(tB,yB(:,3).*yB(:,5),'k:','LineWidth',1.5); hold on;
plot(tC,yC(:,3).*yC(:,5),'b--','LineWidth',1.5);
plot(tF,yF(:,3).*yF(:,5),'g-.','LineWidth',1.5);
plot(tE,yE(:,3).*yE(:,5),'-','Color',[0.85 0.45 0],'LineWidth',1.5);
plot(tO,yO(:,3).*yO(:,5),'r-','LineWidth',2);
ylabel('Total product P\cdot V (g)'); xlim([0 p.tf]); grid on;

subplot(4,1,4);
stairs((0:p.N)*dt, [Fopt; Fopt(end)], 'r-','LineWidth',2); hold on;
stairs((0:p.N)*dt, [F_exp; F_exp(end)], '-','Color',[0.85 0.45 0],'LineWidth',1.5);
legend('Optimized','Best exp. feed','Location','northwest');
ylabel('Feed F (L/h)'); xlabel('Time (h)'); xlim([0 p.tf]); grid on;

fig2 = figure;
plot(tO,yO(:,4),'m-','LineWidth',2); hold on;
plot(tF,yF(:,4),'g-.','LineWidth',1.5);
plot(tE,yE(:,4),'-','Color',[0.85 0.45 0],'LineWidth',1.5);
yline(p.Ko,'--k','Ko');
yline(p.DOmin,'--b','DO_{min}');
legend('Optimized','Best const. feed','Best exp. feed','Location','northeast');
xlabel('Time (h)'); ylabel('DO (mg/L)'); xlim([0 p.tf]);
title('Oxygen under optimal feed'); grid on;

%% 5. Sensitivity of the (fixed) optimal feed to +/-20% parameter changes
names = {'mu_max','Ks','Ki','Yxs','alpha','beta','kLa','m_s'};
J0 = totalProduct(Fopt, y0, p);
dJ = zeros(numel(names),2);
for i = 1:numel(names)
    for j = 1:2
        q = p;  q.(names{i}) = p.(names{i}) * (1 + 0.2*(2*j-3));   % 0.8x, 1.2x
        dJ(i,j) = 100*(totalProduct(Fopt, y0, q) - J0)/J0;
    end
end
fig3 = figure;
bar(dJ); set(gca,'XTickLabel',names,'TickLabelInterpreter','none');
ylabel('Change in total product (%)'); legend('-20%','+20%','Location','best');
title('Parameter sensitivity of the optimal feed (fixed profile)'); grid on;

%% 6. Optional: yield vs DOmin trade-off (re-optimizes for each DOmin)
if runDOsweep   %#ok<UNRCH>
    DOvals = [0 0.5 1 2];
    Jsweep = zeros(size(DOvals));
    for i = 1:numel(DOvals)
        q = p;  q.DOmin = DOvals(i);
        rng(1);
        Fi = optimizeFeed(y0, q, 2);
        Jsweep(i) = totalProduct(Fi, y0, q);
        fprintf('DOmin = %.1f -> product = %.2f g\n', DOvals(i), Jsweep(i));
    end
    fig4 = figure;
    plot(DOvals, Jsweep, 'o-','LineWidth',2);
    xlabel('DO_{min} (mg/L)'); ylabel('Best total product (g)');
    title('Yield vs. oxygen constraint'); grid on;
end

%% 7. Save figures and results to the current folder
saveFig(fig1, 'fig1_fedbatch_optimization.png');
saveFig(fig2, 'fig2_oxygen.png');
saveFig(fig3, 'fig3_sensitivity.png');
if exist('fig4','var'), saveFig(fig4, 'fig4_DOmin_tradeoff.png'); end
save('fedbatch_results.mat','Fopt','tO','yO','F_feas','tF','yF','F_exp','tE','yE','p');
fprintf('\nSaved figures and fedbatch_results.mat in:\n  %s\n', pwd);

%% --- Local functions ---
function saveFig(fig, name)
    try
        exportgraphics(fig, name, 'Resolution', 200);   % R2020a+
    catch
        saveas(fig, name);                              % older versions
    end
end

function Fopt = optimizeFeed(y0, p, nStarts)
    dt = p.tf/p.N;
    b  = p.Vmax - p.V0;                          % free volume (L)
    pq = p;  pq.tol = p.tolFast;                 % fast tolerances for the search only
    toF = @(z) feedFromZ(z, p, dt, b);
    obj = @(z) -penalizedProduct(toF(z), y0, pq);
    opts = optimset('Display','off','MaxFunEvals',1200,'MaxIter',1200, ...
                    'TolX',1e-3,'TolFun',1e-3);
    bestJ = inf;  Fopt = [];
    for k = 1:nStarts
        if k == 1
            F0 = 0.5*(0.8*b/p.tf)*ones(p.N,1);   % gentle, feasible start
        else
            F0 = 0.05 + 0.10*rand(p.N,1);        % low random starts stay feasible
        end
        z = asin(sqrt(min(max(F0/p.Fmax,1e-3),1-1e-3)));
        for r = 1:2                               % restart once to escape stalls
            [z,Jk] = fminsearch(obj, z, opts);
        end
        fprintf('  Start %d: penalized objective = %.2f\n', k, -Jk);
        if Jk < bestJ, bestJ = Jk; Fopt = toF(z); end
    end
end

function F = feedFromZ(z, p, dt, b)
    F = p.Fmax * sin(z(:)).^2;                   % keeps 0 <= F <= Fmax
    tot = sum(F)*dt;
    if tot > b, F = F * b/tot; end               % respect total volume limit
end

function J = penalizedProduct(F, y0, p)
    [T,y] = simulate(F, y0, p);
    prod  = y(end,3)*y(end,5);
    penS  = trapz(T, (max(0, y(:,2)-p.Smax)/p.Smax).^2);
    penDO = trapz(T, (max(0, p.DOmin-y(:,4))/max(p.DOmin,eps)).^2);
    if p.DOmin <= 0, penDO = 0; end
    J = prod - p.wS*penS - p.wDO*penDO;
end

function [F, par] = bestExponentialFeed(y0, p)
    % Fit F(t) = F0*exp(g*t) (two parameters) with the same penalized objective
    dt = p.tf/p.N;  b = p.Vmax - p.V0;
    pq = p;  pq.tol = p.tolFast;
    obj  = @(z) -penalizedProduct(expFeed(z,p,dt,b), y0, pq);
    opts = optimset('Display','off','MaxFunEvals',400,'TolX',1e-3,'TolFun',1e-3);
    bestJ = inf;  zbest = [log(0.01) 0.1];
    for g0 = [0.05 0.10 0.15 0.20]
        [z,J] = fminsearch(obj, [log(0.01) g0], opts);
        if J < bestJ, bestJ = J; zbest = z; end
    end
    F   = expFeed(zbest, p, dt, b);
    par = [exp(zbest(1)), min(max(zbest(2),0),0.5)];
end

function F = expFeed(z, p, dt, b)
    g    = min(max(z(2),0), 0.5);                % growth rate of the feed (1/h)
    tmid = ((1:p.N)' - 0.5)*dt;                  % interval midpoints
    F    = min(p.Fmax, exp(z(1) + g*tmid));
    tot  = sum(F)*dt;
    if tot > b, F = F*b/tot; end                 % respect free-volume limit
end

function Fc = bestConstantFeed(y0, p)
    % Scan constant feed rates; keep the one with the best penalized objective
    % (same objective the optimizer uses, so the comparison is fair).
    b  = p.Vmax - p.V0;
    pq = p;  pq.tol = p.tolFast;
    grid = linspace(0, min(p.Fmax, b/p.tf), 100);
    Jg = zeros(size(grid));
    for i = 1:numel(grid)
        Jg(i) = penalizedProduct(grid(i)*ones(p.N,1), y0, pq);
    end
    [~,ib] = max(Jg);
    lo = grid(max(ib-1,1));  hi = grid(min(ib+1,numel(grid)));
    Fc = fminbnd(@(f) -penalizedProduct(f*ones(p.N,1), y0, pq), lo, hi, ...
                 optimset('TolX',1e-5));
end

function J = totalProduct(F, y0, p)
    [~,y] = simulate(F, y0, p);
    J = y(end,3)*y(end,5);                       % true grams, no penalty
end

function [T,Y] = simulate(F, y0, p)
    dt = p.tf/p.N;  T = [];  Y = [];  y = y0(:);
    opts = odeset('RelTol',p.tol.rel,'AbsTol',p.tol.abs);   % no NonNegative: faster
    for k = 1:p.N
        [t,yk] = ode15s(@(t,y) fedbatch_odes(y,F(k),p), [(k-1)*dt k*dt], y, opts);
        if k > 1, t = t(2:end); yk = yk(2:end,:); end
        T = [T; t];  Y = [Y; yk];    %#ok<AGROW>
        y = yk(end,:)';
    end
end

function dydt = fedbatch_odes(y, F, p)
    X = y(1); S = max(y(2),0); P = y(3); DO = max(y(4),0); V = y(5);
    D = F/V;                                     % dilution rate (1/h)

    mu  = p.mu_max * S/(p.Ks + S + S^2/p.Ki) * DO/(p.Ko + DO);   % Haldane x O2
    ms  = p.m_s * S/(p.Ks + S);                                  % maintenance
    OUR = 1000*(mu/p.Yxo)*X;                                     % mg O2/(L h)

    dydt = [ mu*X - D*X;
            -(mu/p.Yxs + ms)*X + D*(p.Sf - S);
             (p.alpha*mu + p.beta)*X - D*P;
             p.kLa*(p.DOsat - DO) - OUR - D*DO;
             F ];
end