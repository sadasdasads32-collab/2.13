%% Compare two cases using YOUR branch_follow2, overlay ONE clean path per case
clear; clc; close all;

%% ---------- Common mechanical parameters ----------
P0.be1 = 1;
P0.be2 = 0.5;
P0.mu  = 0.2;

P0.al1 = -0.5;
P0.ga1 = 0.4883;
P0.ga2 = 0.4883;

P0.ze1 = 0.111803;

%% ---------- Sweep settings (backward) ----------
Omega_Start = 5.0;
Omega_End   = 0.2;
Omega_Step  = -0.01;
Nsteps      = 5000;

%% ---------- Globals ----------
global Fw FixedOmega
global ParamMin ParamMax   % <-- your branch_follow2 uses these

Fw = 0.02;
FixedOmega = [];           % sweep mode

% lock continuation parameter range (avoid weird stops)
ParamMin = Omega_End;
ParamMax = Omega_Start;

%% ---------- TF option ----------
TF_mode = 'full13';        % 'linear13' or 'full13'
plot_as_points = false;    % if you still see messy lines, set true

%% ---------- Two cases ----------
Case(1).name  = 'Open circuit';
Case(1).lam   = 0.0;
Case(1).kap_e = 0.0;
Case(1).kap_c = 0.0;
Case(1).sigma = 0.0;

Case(2).name  = 'RLC-TID';
Case(2).lam   = 0.18;
Case(2).kap_e = 0.330426;
Case(2).kap_c = 0.292043;
Case(2).sigma = 0.25;

%% =========================
% Run case 1
%% =========================
sysP1 = [P0.be1, P0.be2, P0.mu, P0.al1, P0.ga1, P0.ze1, ...
         Case(1).lam, Case(1).kap_e, Case(1).kap_c, Case(1).sigma, P0.ga2];

fprintf('\n=== Case1: %s ===\n', Case(1).name);
[Om1, TFdB1, x0_guess] = run_one_case_path(sysP1, Omega_Start, Omega_Step, Nsteps, TF_mode);

%% =========================
% Run case 2 (warm start)
%% =========================
sysP2 = [P0.be1, P0.be2, P0.mu, P0.al1, P0.ga1, P0.ze1, ...
         Case(2).lam, Case(2).kap_e, Case(2).kap_c, Case(2).sigma, P0.ga2];

fprintf('\n=== Case2: %s ===\n', Case(2).name);
[Om2, TFdB2] = run_one_case_path(sysP2, Omega_Start, Omega_Step, Nsteps, TF_mode, x0_guess);

%% =========================
% Plot overlay (IMPORTANT: NO SORT!)
%% =========================
figure('Color','w'); hold on; grid on; box on;

if plot_as_points
    semilogx(Om1, TFdB1, '.', 'MarkerSize', 7);
    semilogx(Om2, TFdB2, '.', 'MarkerSize', 7);
else
    semilogx(Om1, TFdB1, 'LineWidth', 1.8);
    semilogx(Om2, TFdB2, 'LineWidth', 1.8);
end

yline(0,'--');
xlim([Omega_End Omega_Start]);
xlabel('\Omega (log scale)');
ylabel('Force Transmissibility 20log_{10}(|F_t|/F_w) (dB)');
title(sprintf('Backward Sweep TF Comparison (NO sort, %s)', TF_mode));
legend({Case(1).name, Case(2).name}, 'Location','best');

ax = gca;
ax.XTick = [0.1 0.2 0.5 1 2 5 10];
ax.XTickLabel = {'10^{-1}','2\times10^{-1}','5\times10^{-1}','10^{0}','2\times10^{0}','5\times10^{0}','10^{1}'};

%% =====================================================================
% Run one case: use YOUR branch_follow2 to get ONE continuation PATH
% Output Om/TFdB are returned in monotone-x order by flipping (NOT sorting).
%% =====================================================================
function [Om_plot, TFdB_plot, x0_guess_out] = run_one_case_path(sysP, Omega_Start, Omega_Step, Nsteps, TF_mode, x0_guess_in)

    global Fw FixedOmega
    FixedOmega = [];

    if nargin < 6, x0_guess_in = []; end

    % ---- Newton at start Omega ----
    y_init = zeros(15,1);
    if ~isempty(x0_guess_in)
        y_init(:) = x0_guess_in(:);
    end
    y_init(end+1) = Omega_Start;

    [x0_full, ok] = newton('nondim_temp2', y_init, sysP);
    if ~ok, error('Newton start failed at Omega_Start'); end
    x0 = x0_full(1:15);
    x0_guess_out = x0;

    % ---- second point ----
    Omega_Next = Omega_Start + Omega_Step;
    y_init2 = [x0; Omega_Next];
    [x1_full, ok] = newton('nondim_temp2', y_init2, sysP);
    if ~ok, error('Newton second point failed'); end
    x1 = x1_full(1:15);

    % ---- YOUR continuation ----
    [x_res, ~] = branch_follow2('nondim_temp2', Nsteps, Omega_Start, Omega_Next, x0, x1, sysP);

    % ---- compute TF ----
    Om = x_res(16,:).'; % in path order (backward sweep => decreasing)

    be2 = sysP(2);
    mu  = sysP(3);
    ze2 = sysP(6);
    ga2 = sysP(11);

    x2 = x_res(6:10,:).'; % Nx5

    % derivative in HB
    W = Om;
    x2_dot = zeros(size(x2));
    x2_dot(:,2) = W .* x2(:,3);
    x2_dot(:,3) = -W .* x2(:,2);
    x2_dot(:,4) = 3*W .* x2(:,5);
    x2_dot(:,5) = -3*W .* x2(:,4);

    if strcmpi(TF_mode, 'full13')
        x2_cub = cubic_proj_013_batch(x2);
    else
        x2_cub = zeros(size(x2));
    end

    Ft = be2*x2 + ga2*x2_cub + 2*mu*ze2*x2_dot;

    Ft1 = sqrt(Ft(:,2).^2 + Ft(:,3).^2);
    Ft3 = sqrt(Ft(:,4).^2 + Ft(:,5).^2);

    if strcmpi(TF_mode, 'full13')
        Ft_amp = sqrt(Ft1.^2 + Ft3.^2);
    else
        Ft_amp = Ft1;
    end

    TF   = Ft_amp ./ Fw;
    TFdB = 20*log10(TF + 1e-300);

    % cleanup invalid
    okk = isfinite(Om) & isfinite(TFdB) & (Om > 0);
    Om = Om(okk); TFdB = TFdB(okk);

    % IMPORTANT:
    % Do NOT sort. Just flip to make x increasing for prettier plot.
    Om_plot   = flipud(Om);
    TFdB_plot = flipud(TFdB);
end

%% ===== cubic projection (same as your nondim_temp2 basis) =====
function cubic = cubic_proj_013_batch(U)
    [~, T_mat, T_inv] = get_AFT_matrices_local();
    X_time  = (T_mat * U.').';
    X3_time = X_time.^3;
    cubic   = (T_inv * X3_time.').';
end

function [N, T_mat, T_inv] = get_AFT_matrices_local()
    persistent pN pT pTinv
    if isempty(pN)
        pN = 64;
        t = (0:pN-1)'*(2*pi/pN);
        c1=cos(t); s1=sin(t); c3=cos(3*t); s3=sin(3*t); dc=ones(pN,1);
        pT = [dc, c1, s1, c3, s3];
        Inv = [dc, 2*c1, 2*s1, 2*c3, 2*s3]';
        pTinv = (1/pN) * Inv;
        pTinv(1,:) = (1/pN) * dc';
    end
    N = pN; T_mat = pT; T_inv = pTinv;
end
