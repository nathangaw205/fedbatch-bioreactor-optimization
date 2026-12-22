% Phase A: Batch Bioreactor Baseline (F = 0)
clear; clc; close all;

%% 1. Parameters (illustrative E. coli values; replace with literature/fitted)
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

%% 2. Initial conditions and simulation
y0    = [0.5; 20; 0; p.DOsat];   % [X S P DO]
tspan = [0 24];

opts = odeset('RelTol',1e-8, 'AbsTol',1e-10, ...
    'NonNegative',1:4, 'Events',@(t,y) depletion(t,y));
[t, y, te] = ode15s(@(t,y) batch_odes(t,y,p), tspan, y0, opts);

X = y(:,1); S = y(:,2); P = y(:,3); DO = y(:,4);

%% 3. Metrics
fprintf('Final biomass:      %.2f g/L\n', X(end));
fprintf('Final product:      %.2f g/L\n', P(end));
fprintf('Overall yield Yp/s: %.3f g/g\n', P(end)/(y0(2)-S(end)));
fprintf('Productivity:       %.3f g/L/h\n', P(end)/t(end));
if ~isempty(te), fprintf('Substrate depleted at t = %.2f h\n', te(1)); end
fprintf('Minimum DO:         %.2f mg/L\n', min(DO));

%% 4. Plot
figure('Position',[100 100 800 600]);
subplot(3,1,1);
yyaxis left;  plot(t,X,'b-','LineWidth',2); ylabel('Biomass X (g/L)');
yyaxis right; plot(t,S,'r--','LineWidth',2); ylabel('Glucose S (g/L)');
title('Batch Bioreactor Baseline (E. coli)'); grid on;
if ~isempty(te), xline(te(1),':k','Depletion'); end

subplot(3,1,2);
plot(t,P,'g-','LineWidth',2); ylabel('Product P (g/L)'); grid on;

subplot(3,1,3);
plot(t,DO,'m-','LineWidth',2); ylabel('DO (mg/L)'); xlabel('Time (h)'); grid on;

%% --- Local functions ---
function dydt = batch_odes(~, y, p)
X = y(1); S = max(y(2),0); DO = max(y(4),0);

% Haldane (substrate inhibition) x oxygen limitation
mu = p.mu_max * S/(p.Ks + S + S^2/p.Ki) * DO/(p.Ko + DO);

% Maintenance consumed only while substrate is available
ms = p.m_s * S/(p.Ks + S);

dXdt  = mu*X;
dSdt  = -(mu/p.Yxs + ms)*X;
dPdt  = (p.alpha*mu + p.beta)*X;               % Luedeking-Piret
OUR   = 1000*(mu/p.Yxo)*X;                     % mg O2/L/h
dDOdt = p.kLa*(p.DOsat - DO) - OUR;

dydt = [dXdt; dSdt; dPdt; dDOdt];
end

function [val, isterm, dir] = depletion(~, y)
val = y(2) - 0.01;   % S falls below 0.01 g/L
isterm = 0;          % record only, don't stop
dir = -1;
end