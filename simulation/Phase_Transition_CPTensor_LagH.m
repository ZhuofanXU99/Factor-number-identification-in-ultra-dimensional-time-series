function results = Phase_Transition_CPTensor_LagH(d_vec, T, r, beta_vec, phi, sigma2, N_runs, seed_base, h, output_dir)
%% PHASE_TRANSITION_CPTENSOR_LAGH  Phase-transition simulation at lag h.
%
% This is the lag-h version of Phase_Transition_CPTensor.m.  The convention
% is kept identical to the original experiment: T is the NUMBER OF LAG
% PAIRS, so the simulation generates n = T+h time points and constructs a
% T-by-T companion matrix from the two windows 1:T and (h+1):(T+h).
%
% INPUTS
%   d_vec      [d_1,...,d_K] tensor mode dimensions
%   T          number of lag-h pairs (and dimension of G_h)
%   r          CP rank
%   beta_vec   [beta_1,...,beta_r]
%   phi        common AR(1) coefficient
%   sigma2     noise variance sigma^2
%   N_runs     Monte-Carlo repetitions
%   seed_base  base random seed (default 2025)
%   h          lag (default 5)
%   output_dir directory for JPG/MAT outputs (default current directory)
%
% MODEL
%   y_t = A*diag(w)*f_t + epsilon_t,
%   w_i = beta_i*(d/T)^(1/4),  epsilon_t ~ N(0,sigma2 I_d).
%
% LAG-h MATRICES
%   Sigma_h = (1/d) * Y(:,1:T)' * Y(:,h+1:T+h)
%   B_h     = diag(ones(T-h,1),-h)   (zero if h>=T)
%   G_h     = sqrt(d/(2*T*sigma2^2)) *
%             (Sigma_h + Sigma_h' - sigma2*(B_h+B_h'))
%
% For AR(1), gamma_f(h)=phi^h.  The lag-h theoretical spike parameters are
%   theta_+ = beta^2/(sqrt(2)*sigma2) * (gamma_f(h)+1)
%   theta_- = beta^2/(sqrt(2)*sigma2) * (gamma_f(h)-1).
%
% IMPLEMENTATION NOTE
% The original code materialized Tensor_Noise and TensorCP_seq before
% vectorizing.  Here we generate the vectorized model directly.  This is
% mathematically the same Gaussian VFM induced by the CP tensor model and
% avoids storing two additional d-by-(T+h) tensors.  Y itself is still
% d-by-(T+h), so the largest supplied case requires a high-memory node.

    if nargin < 8 || isempty(seed_base), seed_base = 2025; end
    if nargin < 9 || isempty(h), h = 5; end
    if nargin < 10 || isempty(output_dir), output_dir = pwd; end

    validateattributes(d_vec, {'numeric'}, {'vector','integer','positive'});
    validateattributes(T, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(r, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(beta_vec, {'numeric'}, {'vector','numel',r,'positive'});
    validateattributes(phi, {'numeric'}, {'scalar','>',-1,'<',1});
    validateattributes(sigma2, {'numeric'}, {'scalar','positive'});
    validateattributes(N_runs, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(h, {'numeric'}, {'scalar','integer','positive'});

    d_vec = double(d_vec(:).');
    beta_vec = double(beta_vec(:).');
    K = numel(d_vec);
    d = prod(d_vec);
    n = T + h;
    w_vec = beta_vec * (d/T)^(1/4);
    gamma_h = phi^h;

    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end

    %% ========================= Theoretical spikes ========================
    theta_pos = beta_vec.^2/(sqrt(2)*sigma2) .* (gamma_h + 1);
    theta_neg = beta_vec.^2/(sqrt(2)*sigma2) .* (gamma_h - 1);

    spike_top_values = nan(1,r);
    spike_bot_values = nan(1,r);
    for i = 1:r
        if theta_pos(i) > 1
            spike_top_values(i) = theta_pos(i) + 1/theta_pos(i);
        end
        if theta_neg(i) < -1
            spike_bot_values(i) = theta_neg(i) + 1/theta_neg(i);
        end
    end

    fprintf('=== Phase Transition Simulation (CP Tensor, lag h=%d) ===\n', h);
    fprintf('Tensor dims: [%s], K=%d, d=%g, T=%d, n=T+h=%d\n', num2str(d_vec), K, d, T, n);
    fprintf('Rank r=%d, phi=%+.4f, gamma_f(h)=phi^h=%+.8f, sigma2=%g\n', r, phi, gamma_h, sigma2);
    fprintf('beta = [%s]\n', num2str(beta_vec, '%.4f '));
    fprintf('w    = [%s]\n', num2str(w_vec, '%.6g '));
    fprintf('theta_pos = [%s]\n', num2str(theta_pos, '%.6f '));
    fprintf('theta_neg = [%s]\n', num2str(theta_neg, '%.6f '));
    fprintf('theoretical top = [%s]\n', local_num2str_nan(spike_top_values));
    fprintf('theoretical bot = [%s]\n', local_num2str_nan(spike_bot_values));
    fprintf('N_runs=%d, seed_base=%d\n\n', N_runs, seed_base);

    %% ========================= Centering matrix B_h ======================
    if h < T
        B_h = diag(ones(T-h,1), -h);
    else
        B_h = zeros(T,T);
    end

    %% ========================= Monte-Carlo ===============================
    sum_eigvals = zeros(T,1);
    sum_top_r = zeros(r,1);
    sum_bot_r = zeros(r,1);

    for run_idx = 1:N_runs
        if run_idx == 1 || mod(run_idx,25) == 0 || run_idx == N_runs
            fprintf('[%s] Run %d / %d\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), run_idx, N_runs);
        end
        rng(seed_base + run_idx - 1, 'twister');

        % Step 1: CP loading vectors.  Each mode loading matrix is obtained
        % by QR of a standard Gaussian matrix, as in the paper appendix.
        A = local_generate_vectorized_cp_loadings(d_vec, r);

        % Step 2: stationary AR(1) factor sequence of length T+h.
        f = zeros(r,n);
        f(:,1) = randn(r,1);
        innov_sd = sqrt(1-phi^2);
        for t = 2:n
            f(:,t) = phi*f(:,t-1) + innov_sd*randn(r,1);
        end

        % Step 3: directly generate vectorized observations.  This avoids
        % Tensor_Noise and TensorCP_seq from the original implementation.
        Y = A * (w_vec(:).*f);
        clear A f;
        % Add Gaussian noise in column blocks so randn does not create a
        % second d-by-(T+h) temporary array.
        noise_block_cols = 16;
        for c0 = 1:noise_block_cols:n
            cc = c0:min(n,c0+noise_block_cols-1);
            Y(:,cc) = Y(:,cc) + sqrt(sigma2)*randn(d,numel(cc));
        end

        % Step 4: lag-h companion sample covariance and G_h.
        Sigma_h = (1/d) * (Y(:,1:T)' * Y(:,h+1:h+T));
        clear Y;
        G_h = sqrt(d/(2*T*sigma2^2)) * ...
              (Sigma_h + Sigma_h' - sigma2*(B_h+B_h'));
        clear Sigma_h;

        % Step 5: eigenvalues and accumulation.
        eigvals = sort(real(eig(G_h)), 'ascend');
        clear G_h;
        sum_eigvals = sum_eigvals + eigvals;
        sum_top_r = sum_top_r + eigvals(end:-1:end-r+1);
        sum_bot_r = sum_bot_r + eigvals(1:r);
    end

    %% ========================= Average results ===========================
    avg_eigvals = sum_eigvals/N_runs;
    avg_top_r = sum_top_r/N_runs;
    avg_bot_r = sum_bot_r/N_runs;
    if T > 2*r
        avg_eigvals_bulk = avg_eigvals(r+1:end-r);
    else
        avg_eigvals_bulk = avg_eigvals;
    end

    fprintf('\n=== Results averaged over %d runs ===\n', N_runs);
    fprintf('Avg top-%d eigenvalues:    [%s]\n', r, num2str(avg_top_r', '%.6f '));
    fprintf('Avg bottom-%d eigenvalues: [%s]\n', r, num2str(avg_bot_r', '%.6f '));

    %% ========================= Plot ======================================
    set(0, 'defaultTextInterpreter', 'latex');
    set(0, 'defaultLegendInterpreter', 'latex');
    set(0, 'defaultAxesTickLabelInterpreter', 'latex');

    factor_colors_emp = zeros(r,3);
    if r >= 1, factor_colors_emp(1,:) = [1.0,0.85,0.0]; end
    if r >= 2, factor_colors_emp(2,:) = [1.0,0.5,0.0]; end
    if r > 2
        extra = lines(r-2); factor_colors_emp(3:r,:) = extra(1:r-2,:);
    end
    factor_colors_theo = zeros(r,3);
    if r >= 1, factor_colors_theo(1,:) = [0.55,0.27,0.07]; end
    if r >= 2, factor_colors_theo(2,:) = [0.8,0.0,0.0]; end
    if r > 2
        extra = lines(r-2); factor_colors_theo(3:r,:) = extra(1:r-2,:);
    end

    edges = linspace(-2,2,600);
    mu_sc = sqrt(max(0,4-edges.^2))/(2*pi);
    fig = figure('Color','w','Visible','off');
    fig.PaperPositionMode = 'auto';
    histogram(avg_eigvals_bulk, 'Normalization','pdf', 'EdgeColor','white', ...
        'FaceColor',[0.3010 0.7450 0.9330], 'DisplayName','Empirical Bulk Density');
    hold on;
    plot(edges, mu_sc, 'r', 'LineWidth',2, 'DisplayName','Semi-Circular Law');

    spike_bar_height = 0.05;
    spike_marker_width = 0.12;
    [~,top_order] = sort(theta_pos,'descend');
    [~,bot_order] = sort(theta_neg,'ascend');
    legend_added_emp = false(r,1);

    for j = 1:r
        fi = top_order(j); x0 = avg_top_r(j);
        x_patch = x0 + spike_marker_width/2*[-1,1,1,-1];
        y_patch = [0,0,spike_bar_height,spike_bar_height];
        if ~legend_added_emp(fi)
            patch(x_patch,y_patch,factor_colors_emp(fi,:), 'EdgeColor','black', ...
                'DisplayName',sprintf('Empirical spike ($\\beta_%d=%g$)',fi,beta_vec(fi)));
            legend_added_emp(fi)=true;
        else
            patch(x_patch,y_patch,factor_colors_emp(fi,:), 'EdgeColor','black','HandleVisibility','off');
        end
    end
    for j = 1:r
        fi = bot_order(j); x0 = avg_bot_r(j);
        x_patch = x0 + spike_marker_width/2*[-1,1,1,-1];
        y_patch = [0,0,spike_bar_height,spike_bar_height];
        if ~legend_added_emp(fi)
            patch(x_patch,y_patch,factor_colors_emp(fi,:), 'EdgeColor','black', ...
                'DisplayName',sprintf('Empirical spike ($\\beta_%d=%g$)',fi,beta_vec(fi)));
            legend_added_emp(fi)=true;
        else
            patch(x_patch,y_patch,factor_colors_emp(fi,:), 'EdgeColor','black','HandleVisibility','off');
        end
    end

    legend_added_theo = false(r,1);
    for fi = 1:r
        if ~isnan(spike_top_values(fi))
            if ~legend_added_theo(fi)
                plot(spike_top_values(fi),0,'o','MarkerFaceColor',factor_colors_theo(fi,:), ...
                    'MarkerEdgeColor','k','MarkerSize',8, ...
                    'DisplayName',sprintf('Theoretical spike ($\\beta_%d=%g$)',fi,beta_vec(fi)));
                legend_added_theo(fi)=true;
            else
                plot(spike_top_values(fi),0,'o','MarkerFaceColor',factor_colors_theo(fi,:), ...
                    'MarkerEdgeColor','k','MarkerSize',8,'HandleVisibility','off');
            end
        end
        if ~isnan(spike_bot_values(fi))
            if ~legend_added_theo(fi)
                plot(spike_bot_values(fi),0,'o','MarkerFaceColor',factor_colors_theo(fi,:), ...
                    'MarkerEdgeColor','k','MarkerSize',8, ...
                    'DisplayName',sprintf('Theoretical spike ($\\beta_%d=%g$)',fi,beta_vec(fi)));
                legend_added_theo(fi)=true;
            else
                plot(spike_bot_values(fi),0,'o','MarkerFaceColor',factor_colors_theo(fi,:), ...
                    'MarkerEdgeColor','k','MarkerSize',8,'HandleVisibility','off');
            end
        end
    end

    theo_non_nan = [spike_top_values(~isnan(spike_top_values)), spike_bot_values(~isnan(spike_bot_values))];
    all_spike_vals = [avg_top_r(:); avg_bot_r(:); theo_non_nan(:)];
    x_min = min([-2;all_spike_vals])-0.5;
    x_max = max([ 2;all_spike_vals])+0.5;
    yl = ylim; y_max = max(0.47,yl(2));
    axis([x_min,x_max,0,y_max]);

    d_str = char(strjoin(string(d_vec),'\\times '));
    beta_str = char(strjoin(string(beta_vec),', '));
    title(sprintf('$h=%d$, $d=[%s]$, $T=%d$, $r=%d$, $\\phi=%.2f$, $\\sigma^2=%g$, $\\beta=[%s]$', ...
        h,d_str,T,r,phi,sigma2,beta_str), 'Interpreter','latex','FontSize',11);
    xlabel('Eigenvalues','Interpreter','latex'); ylabel('Density','Interpreter','latex');
    legend('show','Interpreter','latex','Location','northeast','FontSize',9);
    box on; grid off; set(gca,'FontSize',12,'LineWidth',0.8,'TickDir','in'); hold off;

    %% ========================= Save ======================================
    phi_str = strrep(sprintf('%.2f',phi),'.','p');
    if phi < 0, phi_str = strrep(phi_str,'-','neg'); end
    beta_save_str = strrep(strtrim(num2str(beta_vec,'%.2f ')),' ','_');
    stem = sprintf('Phase_CPTensor_Lag%d_d%s_T%d_r%d_phi%s_beta%s', ...
        h,char(strjoin(string(d_vec),'x')),T,r,phi_str,beta_save_str);
    jpg_file = fullfile(output_dir, [stem '.jpg']);
    mat_file = fullfile(output_dir, [stem '.mat']);
    exportgraphics(fig,jpg_file,'Resolution',300);
    close(fig);

    results = struct();
    results.h = h; results.d_vec = d_vec; results.d = d; results.T = T;
    results.r = r; results.beta_vec = beta_vec; results.phi = phi;
    results.gamma_h = gamma_h; results.sigma2 = sigma2; results.N_runs = N_runs;
    results.seed_base = seed_base; results.w_vec = w_vec;
    results.theta_pos = theta_pos; results.theta_neg = theta_neg;
    results.theoretical_top = spike_top_values; results.theoretical_bottom = spike_bot_values;
    results.avg_eigvals = avg_eigvals; results.avg_top_r = avg_top_r; results.avg_bot_r = avg_bot_r;
    results.jpg_file = char(jpg_file);
    save(mat_file,'results','-v7.3');

    fprintf('Saved figure: %s\n', jpg_file);
    fprintf('Saved results: %s\n', mat_file);
end

function A = local_generate_vectorized_cp_loadings(d_vec, r)
    K = numel(d_vec);
    mode_A = cell(1,K);
    for k = 1:K
        if d_vec(k) < r
            error('Each d_k must be >= r. Got d_%d=%d < r=%d.', k, d_vec(k), r);
        end
        [Q,~] = qr(randn(d_vec(k),r),0);
        mode_A{k} = Q(:,1:r);
    end

    d = prod(d_vec);
    A = zeros(d,r);
    for i = 1:r
        v = mode_A{1}(:,i);
        for k = 2:K
            % MATLAB column-major vec of an outer product corresponds to
            % kron(new_mode, accumulated_previous_modes).
            v = kron(mode_A{k}(:,i),v);
        end
        A(:,i) = v;
    end
end

function s = local_num2str_nan(x)
    parts = strings(1,numel(x));
    for i = 1:numel(x)
        if isnan(x(i)), parts(i) = "--"; else, parts(i) = sprintf('%.6f',x(i)); end
    end
    s = char(strjoin(parts,' '));
end
