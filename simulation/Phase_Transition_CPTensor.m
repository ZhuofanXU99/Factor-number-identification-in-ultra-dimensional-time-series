function Phase_Transition_CPTensor(d_vec, T, r, beta_vec, phi, sigma2, N_runs, seed_base)
%% PHASE_TRANSITION_CPTENSOR  Simulate phase transition of eigenvalues of G
%  built from a CP tensor time series.
%
%  INPUTS:
%    d_vec     - [d_1, d_2, ..., d_K] tensor mode dimensions (row vector)
%    T         - sample size (number of lag pairs)
%    r         - CP rank (number of factors)
%    beta_vec  - [beta_1, ..., beta_r] signal strength for each factor
%    phi       - AR(1) coefficient for all factors
%    sigma2    - noise variance (sigma^2)
%    N_runs    - number of Monte-Carlo repetitions
%    seed_base - (optional) base random seed, default 2025
%
%  Model (Theorem 2.4):
%    X_t = sum_{i=1}^r w_i f_{it} a_{i1} \otimes ... \otimes a_{iK} + E_t
%    w_i = beta_i * (d/T)^{1/4}
%    G = sqrt(d/(2*T*sigma2^2)) * (Sigma_hat + Sigma_hat' - sigma2*(B1+B1'))
%
%  Dependencies: Generate_CP_component.m, generate_semi_unitary_matrix.m

    if nargin < 8
        seed_base = 2025;
    end

    %% ========================= Derived Quantities =========================
    K = length(d_vec);
    d = prod(d_vec);
    w_vec = beta_vec * (d / T)^(1/4);
    gamma1 = phi;  % AR(1) lag-1 autocorrelation

    %% ========================= Theoretical Spikes =========================
    theta_pos = beta_vec.^2 / (sqrt(2) * sigma2) .* (gamma1 + 1);
    theta_neg = beta_vec.^2 / (sqrt(2) * sigma2) .* (gamma1 - 1);

    spike_top_values = [];
    spike_top_factor = [];
    spike_bot_values = [];
    spike_bot_factor = [];

    for i = 1:r
        if abs(theta_pos(i)) > 1
            spike_top_values(end+1) = theta_pos(i) + 1/theta_pos(i); %#ok<AGROW>
            spike_top_factor(end+1) = i; %#ok<AGROW>
        end
        if abs(theta_neg(i)) > 1
            spike_bot_values(end+1) = theta_neg(i) + 1/theta_neg(i); %#ok<AGROW>
            spike_bot_factor(end+1) = i; %#ok<AGROW>
        end
    end

    theoretical_spikes = sort([spike_top_values, spike_bot_values]);

    %% Print info
    fprintf('=== Phase Transition Simulation (CP Tensor) ===\n');
    fprintf('Tensor dims: [%s], K=%d, d=%d, T=%d\n', num2str(d_vec), K, d, T);
    fprintf('Rank r=%d, phi=%.2f, sigma2=%.2f\n', r, phi, sigma2);
    fprintf('beta = [%s]\n', num2str(beta_vec, '%.2f '));
    fprintf('w   = [%s]\n', num2str(w_vec, '%.4f '));
    fprintf('theta_pos = [%s]\n', num2str(theta_pos, '%.4f '));
    fprintf('theta_neg = [%s]\n', num2str(theta_neg, '%.4f '));
    fprintf('Theoretical top spikes: [%s]\n', num2str(spike_top_values, '%.4f '));
    fprintf('Theoretical bot spikes: [%s]\n', num2str(spike_bot_values, '%.4f '));
    fprintf('N_runs = %d\n\n', N_runs);

    %% ========================= Monte-Carlo Simulation =====================
    sum_eigvals = zeros(T, 1);
    sum_top_r = zeros(r, 1);
    sum_bot_r = zeros(r, 1);

    for run_idx = 1:N_runs
        if mod(run_idx, 50) == 0 || run_idx == 1
            fprintf('  Run %d / %d ...\n', run_idx, N_runs);
        end

        seed = seed_base + run_idx - 1;
        rng(seed);

        %% --- Step 1: Generate CP components ---
        [li_cp_compo_r, ~] = Generate_CP_component(d_vec, K, r);

        %% --- Step 2: Generate AR(1) factor time series ---
        n = T + 1;
        var_u = 1 - phi^2;
        f = zeros(r, n);
        f(:, 1) = randn(r, 1);
        for t = 2:n
            f(:, t) = phi * f(:, t-1) + sqrt(var_u) * randn(r, 1);
        end

        %% --- Step 3: Build CP Tensor sequence ---
        dT = [d_vec, n];
        Tensor_Noise = sqrt(sigma2) * randn(dT);
        TensorCP_seq = zeros(dT);

        for t = 1:n
            temp = zeros(d_vec);
            for i = 1:r
                temp = temp + w_vec(i) * f(i, t) * li_cp_compo_r{i};
            end
            idx = repmat({':'}, 1, K);
            idx{K+1} = t;
            TensorCP_seq(idx{:}) = temp + Tensor_Noise(idx{:});
        end

        %% --- Step 4: Vectorize ---
        Y = local_tensorSeq_to_vecSeq(TensorCP_seq, K);

        %% --- Step 5: Construct G and eigenvalues ---
        Sigma1 = (1/d) * Y(:, 1:T)' * Y(:, 2:n);
        B1 = diag(ones(T-1, 1), -1);
        G = sqrt(d / (2 * T * sigma2^2)) * (Sigma1 + Sigma1' - sigma2 * (B1 + B1'));

        eigvals = sort(real(eig(G)));

        %% --- Step 6: Accumulate ---
        sum_eigvals = sum_eigvals + eigvals;
        sum_top_r = sum_top_r + eigvals(end:-1:end-r+1);
        sum_bot_r = sum_bot_r + eigvals(1:r);
    end

    %% ========================= Average Results ============================
    avg_eigvals = sum_eigvals / N_runs;
    avg_top_r = sum_top_r / N_runs;
    avg_bot_r = sum_bot_r / N_runs;

    avg_eigvals_bulk = avg_eigvals(r+1 : end-r);

    fprintf('\n=== Results (averaged over %d runs) ===\n', N_runs);
    fprintf('Avg top-%d eigenvalues:    [%s]\n', r, num2str(avg_top_r', '%.4f '));
    fprintf('Avg bottom-%d eigenvalues: [%s]\n', r, num2str(avg_bot_r', '%.4f '));

    %% ========================= Plotting ==================================
    % --- Use LaTeX interpreter for all text ---
    set(0, 'defaultTextInterpreter', 'latex');
    set(0, 'defaultLegendInterpreter', 'latex');
    set(0, 'defaultAxesTickLabelInterpreter', 'latex');

    % Color scheme for factors
    factor_colors_emp = zeros(r, 3);
    if r >= 1
        factor_colors_emp(1,:) = [1.0, 0.85, 0.0];   % yellow for beta_1
    end
    if r >= 2
        factor_colors_emp(2,:) = [1.0, 0.5, 0.0];    % orange for beta_2
    end
    if r > 2
        extra = lines(r-2);
        factor_colors_emp(3:r,:) = extra(1:r-2,:);
    end

    factor_colors_theo = zeros(r, 3);
    if r >= 1
        factor_colors_theo(1,:) = [0.55, 0.27, 0.07]; % brown for beta_1
    end
    if r >= 2
        factor_colors_theo(2,:) = [0.8, 0.0, 0.0];    % dark red for beta_2
    end
    if r > 2
        extra = lines(r-2);
        factor_colors_theo(3:r,:) = extra(1:r-2,:);
    end

    % Semi-circle law density
    edges = linspace(-2, 2, 600);
    mu_sc = sqrt(max(0, 4 - edges.^2)) / (2*pi);

    fig = figure('Color', 'w');
    fig.PaperPositionMode = 'auto';
    fig_pos = fig.PaperPosition;
    fig.PaperSize = [fig_pos(3) fig_pos(4)];

    % Histogram of bulk eigenvalues
    histogram(avg_eigvals_bulk, ...
        'Normalization', 'pdf', ...
        'EdgeColor', 'white', ...
        'FaceColor', [0.3010 0.7450 0.9330], ...
        'DisplayName', 'Empirical Bulk Density');
    hold on;

    % Semi-circle law
    plot(edges, mu_sc, 'r', ...
        'LineWidth', 2, ...
        'DisplayName', 'Semi-Circular Law');

    %% --- Plot empirical spikes ---
    spike_bar_height = 0.05;
    spike_marker_width = 0.12;

    [~, top_order] = sort(theta_pos, 'descend');
    [~, bot_order] = sort(theta_neg, 'ascend');

    legend_added_emp = false(r, 1);

    % Top-r empirical spikes
    for j = 1:r
        factor_idx = top_order(j);
        x0 = avg_top_r(j);
        x_patch = x0 + spike_marker_width/2 * [-1, 1, 1, -1];
        y_patch = [0, 0, spike_bar_height, spike_bar_height];
        if ~legend_added_emp(factor_idx)
            patch(x_patch, y_patch, factor_colors_emp(factor_idx,:), ...
                'EdgeColor', 'black', ...
                'DisplayName', sprintf('Empirical spike ($\\beta_%d = %g$)', factor_idx, beta_vec(factor_idx)));
            legend_added_emp(factor_idx) = true;
        else
            patch(x_patch, y_patch, factor_colors_emp(factor_idx,:), ...
                'EdgeColor', 'black', ...
                'HandleVisibility', 'off');
        end
    end

    % Bottom-r empirical spikes
    for j = 1:r
        factor_idx = bot_order(j);
        x0 = avg_bot_r(j);
        x_patch = x0 + spike_marker_width/2 * [-1, 1, 1, -1];
        y_patch = [0, 0, spike_bar_height, spike_bar_height];
        if ~legend_added_emp(factor_idx)
            patch(x_patch, y_patch, factor_colors_emp(factor_idx,:), ...
                'EdgeColor', 'black', ...
                'DisplayName', sprintf('Empirical spike ($\\beta_%d = %g$)', factor_idx, beta_vec(factor_idx)));
            legend_added_emp(factor_idx) = true;
        else
            patch(x_patch, y_patch, factor_colors_emp(factor_idx,:), ...
                'EdgeColor', 'black', ...
                'HandleVisibility', 'off');
        end
    end

    %% --- Plot theoretical spikes ---
    legend_added_theo = false(r, 1);

    for j = 1:length(spike_top_values)
        fi = spike_top_factor(j);
        if ~legend_added_theo(fi)
            plot(spike_top_values(j), 0, 'o', ...
                'MarkerFaceColor', factor_colors_theo(fi,:), ...
                'MarkerEdgeColor', 'k', ...
                'MarkerSize', 8, ...
                'DisplayName', sprintf('Theoretical spike ($\\beta_%d = %g$)', fi, beta_vec(fi)));
            legend_added_theo(fi) = true;
        else
            plot(spike_top_values(j), 0, 'o', ...
                'MarkerFaceColor', factor_colors_theo(fi,:), ...
                'MarkerEdgeColor', 'k', ...
                'MarkerSize', 8, ...
                'HandleVisibility', 'off');
        end
    end

    for j = 1:length(spike_bot_values)
        fi = spike_bot_factor(j);
        if ~legend_added_theo(fi)
            plot(spike_bot_values(j), 0, 'o', ...
                'MarkerFaceColor', factor_colors_theo(fi,:), ...
                'MarkerEdgeColor', 'k', ...
                'MarkerSize', 8, ...
                'DisplayName', sprintf('Theoretical spike ($\\beta_%d = %g$)', fi, beta_vec(fi)));
            legend_added_theo(fi) = true;
        else
            plot(spike_bot_values(j), 0, 'o', ...
                'MarkerFaceColor', factor_colors_theo(fi,:), ...
                'MarkerEdgeColor', 'k', ...
                'MarkerSize', 8, ...
                'HandleVisibility', 'off');
        end
    end

    %% Axes, labels, and legend
    all_spike_vals = [avg_top_r(:); avg_bot_r(:); theoretical_spikes(:)];
    x_min = min([-2; all_spike_vals]) - 0.5;
    x_max = max([2; all_spike_vals]) + 0.5;
    y_max = max([0.47, ylim * [0; 1]]);
    axis([x_min, x_max, 0, y_max]);

    % Title - LaTeX (use double backslash to avoid \t escape in \times)
    d_str = strjoin(string(d_vec), '\\times ');
    beta_str = strjoin(string(beta_vec), ', ');
    title_str = sprintf('$d=[%s]$, $T=%d$, $r=%d$, $\\phi=%.2f$, $\\sigma^2=%g$, $\\beta=[%s]$', ...
        d_str, T, r, phi, sigma2, beta_str);
    title(title_str, 'Interpreter', 'latex', 'FontSize', 11);

    xlabel('Eigenvalues', 'Interpreter', 'latex');
    ylabel('Density', 'Interpreter', 'latex');
    legend('show', 'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 9);
    box on;
    grid off;
    set(gca, 'FontSize', 12, 'LineWidth', 0.8, 'TickDir', 'in');
    hold off;

    %% Save figure
    phi_str = strrep(sprintf('%.2f', phi), '.', 'p');
    if phi < 0
        phi_str = strrep(phi_str, '-', 'neg');
    end
    beta_save_str = strrep(strtrim(num2str(beta_vec, '%.2f ')), ' ', '_');
    output_file = sprintf('Phase_CPTensor_d%s_T%d_r%d_phi%s_beta%s.jpg', ...
        strjoin(string(d_vec), 'x'), T, r, phi_str, beta_save_str);
    exportgraphics(fig, output_file, 'Resolution', 300);
    fprintf('Saved figure to %s\n', output_file);
end


%% ===================== Local Helper Function ==========================
function vec_seq = local_tensorSeq_to_vecSeq(Tensor_seq, K)
    sz = size(Tensor_seq);
    d_total = prod(sz(1:K));
    n_local = sz(K+1);
    vec_seq = zeros(d_total, n_local);
    for t = 1:n_local
        idx = repmat({':'}, 1, K);
        idx{K+1} = t;
        slice = Tensor_seq(idx{:});
        vec_seq(:, t) = slice(:);
    end
end
