clc; clear; close all;

[input_name, input_folder] = uigetfile( ...
    {'*.xlsx;*.xls;*.csv', 'Well-log data files (*.xlsx, *.xls, *.csv)'}, ...
    'Select the well-log T2 input file');
if isequal(input_name, 0)
    return;
end
infile = fullfile(input_folder, input_name);

[output_name, output_folder] = uiputfile( ...
    {'*.xlsx', 'Excel workbook (*.xlsx)'}, ...
    'Save the corrected well-log T2 spectra', ...
    fullfile(input_folder, 'well_log_t2_corrected.xlsx'));
if isequal(output_name, 0)
    return;
end
outfile = fullfile(output_folder, output_name);
if strcmpi(infile, outfile)
    error('Choose an output file different from the input file.');
end

if exist('lsqnonlin', 'file') == 0
    error('This script requires lsqnonlin from MATLAB Optimization Toolbox.');
end

N = 30;
Nfine = 200;
T2min = 0.3;
T2max = 3000.0;

poro_threshold = 6.0;

do_first_peak_prefilter     = true;
first_peak_valley_ms_limit  = 5.0;
first_peak_smooth_span      = 3;
first_peak_min_height_ratio = 0.03;

init_bw_amp_ratio  = 0.95;
init_bw_mu_ms      = 8;
init_bw_sig        = 0.40;

init_mw_amp_ratio  = 0.30;
init_mw_mu_ms      = 60;
init_mw_sig        = 0.28;

init_oil_amp_ratio = 0.20;
init_oil_mu_ms     = 140;
init_oil_sig       = 0.25;

bw_mu_lb_ms  = 0.3;    bw_mu_ub_ms  = 30;
mw_mu_lb_ms  = 5;      mw_mu_ub_ms  = 120;
oil_mu_lb_ms = 25;     oil_mu_ub_ms = 400;

sig_lb = 0.08;
sig_ub = 0.90;

w_strength = 1.5;

bw_onset_t2    = 0.8;
bw_onset_sharp = 10.0;

oil_to_water_shift   = 0.08;
water_broaden_factor = 0.60;

left_block_t2 = 3.0;
left_sharp    = 10.0;

manual_water_right_limit = 110;
right_edge_ratio         = 0.75;
right_taper_ratio_start  = 0.88;
water_right_sharp        = 3.0;

blend_center_ratio = 1.15;
blend_width_log    = 0.12;

do_smooth_wmap      = true;
smooth_span_wmap    = 7;
do_smooth_mwfull    = true;
smooth_span_mwfull  = 5;

use_prev_as_init = true;

opts = optimset( ...
    'Display', 'off', ...
    'MaxIter', 800, ...
    'TolFun', 1e-10, ...
    'TolX', 1e-10);

T = readtable(infile);
if isempty(T) || width(T) < N + 2
    error('The input table must contain data rows and at least %d columns: depth, porosity, and %d T2 amplitudes in that order.', N + 2, N);
end
nDepth = size(T,1);

if iscell(T{:,1})
    depth = str2double(T{:,1});
else
    depth = T{:,1};
end

if iscell(T{:,2})
    poro = str2double(T{:,2});
else
    poro = T{:,2};
end
poro(isnan(poro)) = 0;

Y = zeros(nDepth, N);
for k = 1:N
    col = T{:, k+2};
    if iscell(col)
        col_clean = regexprep(col, '^''+', '');
        col_clean = strtrim(col_clean);
        Y(:,k) = str2double(col_clean);
    else
        Y(:,k) = col;
    end
end
Y(isnan(Y)) = 0;
Y(Y<0) = 0;

i = (1:N)';
x_exp = T2min * (T2max/T2min).^((i-1)/(N-1));
x_exp = x_exp(:);
logx  = log10(x_exp);

i2 = (1:Nfine)';
x_fine = T2min * (T2max/T2min).^((i2-1)/(Nfine-1));
x_fine = x_fine(:);
logx_fine = log10(x_fine);

u_from_ms = @(t2) log10(t2);

gauss_log = @(A, mu, s, xlog) A .* exp(-0.5 * ((xlog - mu) ./ s).^2);

bw_gate_fun = @(xlog) 1 ./ (1 + exp(-(xlog - log10(bw_onset_t2)) * bw_onset_sharp));

bw_fun = @(A, mu, s, xlog) gauss_log(A, mu, s, xlog) .* bw_gate_fun(xlog);

mw_fun  = @(A, mu, s, xlog) gauss_log(A, mu, s, xlog);
oil_fun = @(A, mu, s, xlog) gauss_log(A, mu, s, xlog);

model_fun = @(p, xlog) ...
    bw_fun(p(1), p(2), p(3), xlog) + ...
    mw_fun(p(4), p(5), p(6), xlog) + ...
    oil_fun(p(7), p(8), p(9), xlog);

Y_fit        = zeros(nDepth, N);
Y_bw         = zeros(nDepth, N);
Y_mw         = zeros(nDepth, N);
Y_oil        = zeros(nDepth, N);
Y_wmap       = zeros(nDepth, N);
Y_bw_full    = zeros(nDepth, N);
Y_mw_full    = zeros(nDepth, N);
Y_water_full = zeros(nDepth, N);

P_fit        = nan(nDepth, 9);
RMSE_3       = nan(nDepth, 1);
R2_3         = nan(nDepth, 1);

alpha_corr            = zeros(nDepth, 1);
water_right_limit_all = nan(nDepth,1);
oil_right_edge_all    = nan(nDepth,1);

first_peak_filter_flag      = false(nDepth,1);
first_peak_right_valley_all = nan(nDepth,1);

S_bw_all         = nan(nDepth,1);
S_mw_all         = nan(nDepth,1);
S_oil_all        = nan(nDepth,1);
S_water_full_all = nan(nDepth,1);
S_wmap_all       = nan(nDepth,1);

p_prev = [];

for r = 1:nDepth

    y_exp = Y(r,:)';
    y_exp(isnan(y_exp)) = 0;
    y_exp(y_exp < 0) = 0;

    y_exp_raw = y_exp;

    Amax_raw = max(y_exp_raw);
    if Amax_raw <= 0
        continue;
    end

    if poro(r) < poro_threshold
        alpha = 0;
    else
        alpha = 1;
    end
    alpha_corr(r) = alpha;

    if alpha == 0
        Y_fit(r,:)        = 0;
        Y_bw(r,:)         = 0;
        Y_mw(r,:)         = 0;
        Y_oil(r,:)        = 0;
        Y_wmap(r,:)       = 0;
        Y_bw_full(r,:)    = 0;
        Y_mw_full(r,:)    = y_exp_raw';
        Y_water_full(r,:) = y_exp_raw';
        p_prev = [];
        continue;
    end

    y_first_peak_part = zeros(size(y_exp_raw));

    if do_first_peak_prefilter
        [y_exp, y_first_peak_part, did_first_peak_filter, first_peak_valley_t2] = ...
            filter_first_peak_if_needed( ...
                y_exp_raw, x_exp, ...
                first_peak_valley_ms_limit, ...
                first_peak_smooth_span, ...
                first_peak_min_height_ratio);

        first_peak_filter_flag(r)      = did_first_peak_filter;
        first_peak_right_valley_all(r) = first_peak_valley_t2;
    end

    Amax = max(y_exp);

    if Amax <= 0
        Y_fit(r,:)        = y_first_peak_part';
        Y_bw(r,:)         = y_first_peak_part';
        Y_mw(r,:)         = 0;
        Y_oil(r,:)        = 0;
        Y_wmap(r,:)       = 0;
        Y_bw_full(r,:)    = y_first_peak_part';
        Y_mw_full(r,:)    = 0;
        Y_water_full(r,:) = y_first_peak_part';

        S_bw_all(r)         = trapz(logx, y_first_peak_part);
        S_mw_all(r)         = 0;
        S_oil_all(r)        = 0;
        S_wmap_all(r)       = 0;
        S_water_full_all(r) = trapz(logx, y_first_peak_part);

        p_prev = [];
        continue;
    end

    if use_prev_as_init && ~isempty(p_prev) && all(isfinite(p_prev))
        p0 = p_prev;
        prev_model_max = max(model_fun(p_prev, logx));
        if prev_model_max > 0
            scale0 = Amax / prev_model_max;
            p0([1,4,7]) = p0([1,4,7]) * scale0;
        end
    else
        p0 = [ ...
            init_bw_amp_ratio*Amax,  u_from_ms(init_bw_mu_ms),  init_bw_sig, ...
            init_mw_amp_ratio*Amax,  u_from_ms(init_mw_mu_ms),  init_mw_sig, ...
            init_oil_amp_ratio*Amax, u_from_ms(init_oil_mu_ms), init_oil_sig ...
        ];
    end

    lb = [ ...
        0,       u_from_ms(bw_mu_lb_ms),  sig_lb, ...
        0,       u_from_ms(mw_mu_lb_ms),  sig_lb, ...
        0,       u_from_ms(oil_mu_lb_ms), sig_lb ...
    ];

    ub = [ ...
        2*Amax,  u_from_ms(bw_mu_ub_ms),  sig_ub, ...
        2*Amax,  u_from_ms(mw_mu_ub_ms),  sig_ub, ...
        2*Amax,  u_from_ms(oil_mu_ub_ms), sig_ub ...
    ];

    w = ones(size(y_exp));
    w = w + w_strength * (y_exp / max(y_exp));
    sqrtw = sqrt(w);

    obj_fun = @(p) sqrtw .* (model_fun(p, logx) - y_exp);

    try
        p_fit = lsqnonlin(obj_fun, p0, lb, ub, opts);
    catch
        Y_fit(r,:)        = y_exp_raw';
        Y_bw(r,:)         = y_first_peak_part';
        Y_mw(r,:)         = y_exp';
        Y_oil(r,:)        = 0;
        Y_wmap(r,:)       = 0;
        Y_bw_full(r,:)    = y_first_peak_part';
        Y_mw_full(r,:)    = y_exp';
        Y_water_full(r,:) = y_exp_raw';
        p_prev = [];
        continue;
    end

    p_prev = p_fit;
    P_fit(r,:) = p_fit;

    y_bw  = bw_fun (p_fit(1), p_fit(2), p_fit(3), logx);
    y_mw  = mw_fun (p_fit(4), p_fit(5), p_fit(6), logx);
    y_oil = oil_fun(p_fit(7), p_fit(8), p_fit(9), logx);
    y_fit = y_bw + y_mw + y_oil;

    y_bw_out  = y_bw  + y_first_peak_part;
    y_fit_out = y_fit + y_first_peak_part;

    Y_bw(r,:)  = y_bw_out';
    Y_mw(r,:)  = y_mw';
    Y_oil(r,:) = y_oil';
    Y_fit(r,:) = y_fit_out';

    rmse_3 = sqrt(mean((y_exp_raw - y_fit_out).^2));
    ss_res = sum((y_exp_raw - y_fit_out).^2);
    ss_tot = sum((y_exp_raw - mean(y_exp_raw)).^2);

    if ss_tot > 0
        r2_3 = 1 - ss_res / ss_tot;
    else
        r2_3 = NaN;
    end

    RMSE_3(r) = rmse_3;
    R2_3(r)   = r2_3;

    S_bw_all(r)  = trapz(logx, y_bw_out);
    S_mw_all(r)  = trapz(logx, y_mw);
    S_oil_all(r) = trapz(logx, y_oil);

    y_bw_fine  = bw_fun (p_fit(1), p_fit(2), p_fit(3), logx_fine);
    y_mw_fine  = mw_fun (p_fit(4), p_fit(5), p_fit(6), logx_fine);
    y_oil_fine = oil_fun(p_fit(7), p_fit(8), p_fit(9), logx_fine);

    y_bw_fine(y_bw_fine < 0)   = 0;
    y_mw_fine(y_mw_fine < 0)   = 0;
    y_oil_fine(y_oil_fine < 0) = 0;

    S_o_fine = trapz(logx_fine, y_oil_fine);

    if S_o_fine <= 0
        y_wmap_blend_fine = zeros(size(y_oil_fine));
        y_bw_full_fine    = y_bw_fine;
        y_mw_full_fine    = y_mw_fine;
        y_water_full_fine = y_bw_full_fine + y_mw_full_fine;

        water_right_limit_all(r) = NaN;
        oil_right_edge_all(r)    = NaN;
    else
        oil_sum = sum(y_oil_fine);
        mu_oil = sum(logx_fine .* y_oil_fine) / (oil_sum + eps);
        sigma_oil = sqrt(sum(((logx_fine - mu_oil).^2) .* y_oil_fine) / (oil_sum + eps));

        idx_oil = find(y_oil_fine > 0.02 * max(y_oil_fine));
        if ~isempty(idx_oil)
            oil_right_edge = x_fine(idx_oil(end));
        else
            oil_right_edge = manual_water_right_limit;
        end
        oil_right_edge_all(r) = oil_right_edge;

        water_right_limit = min(manual_water_right_limit, right_edge_ratio * oil_right_edge);
        water_right_limit_all(r) = water_right_limit;

        y_wmap_fine = zeros(size(y_oil_fine));
        sigma_base = max(0.04, sigma_oil);

        for j = 1:Nfine
            if y_oil_fine(j) > 0
                mu_j = logx_fine(j);
                mu_j_new = mu_j - oil_to_water_shift;
                sigma_j_new = max(0.04, sigma_base * water_broaden_factor);

                y_wmap_fine = y_wmap_fine + ...
                    y_oil_fine(j) * exp(-0.5 * ((logx_fine - mu_j_new) ./ sigma_j_new).^2);
            end
        end

        S_tmp = trapz(logx_fine, y_wmap_fine);
        if S_tmp > 0
            y_wmap_fine = y_wmap_fine * (S_o_fine / S_tmp);
        end

        y_wmap_fine(isnan(y_wmap_fine)) = 0;
        y_wmap_fine(isinf(y_wmap_fine)) = 0;

        left_window = 1 ./ (1 + exp(-(logx_fine - log10(left_block_t2)) * left_sharp));
        y_wmap_fine = y_wmap_fine .* left_window;

        taper_start = right_taper_ratio_start * water_right_limit;
        right_window = ones(size(x_fine));

        idx_taper = x_fine > taper_start;
        if any(idx_taper)
            z = (log10(x_fine(idx_taper)) - log10(taper_start)) ./ ...
                (log10(water_right_limit) - log10(taper_start) + eps);
            z = min(max(z,0),1);
            right_window(idx_taper) = 0.5 * (1 + cos(pi * z));
        end

        idx_far = x_fine > water_right_limit;
        if any(idx_far)
            right_window(idx_far) = right_window(idx_far) .* ...
                exp(-water_right_sharp * (log10(x_fine(idx_far)) - log10(water_right_limit)));
        end

        y_wmap_fine = y_wmap_fine .* right_window;

        mw_peak_t2 = 10^(p_fit(5));
        blend_center_t2 = blend_center_ratio * mw_peak_t2;
        blend_window = 1 ./ (1 + exp(-(logx_fine - log10(blend_center_t2)) / blend_width_log));

        y_wmap_blend_fine = y_wmap_fine .* blend_window;

        if do_smooth_wmap
            kernel_w = ones(smooth_span_wmap,1) / smooth_span_wmap;
            y_wmap_blend_fine = conv(y_wmap_blend_fine, kernel_w, 'same');
        end
        y_wmap_blend_fine(y_wmap_blend_fine < 0) = 0;

        y_wmap_blend_fine = alpha * y_wmap_blend_fine;

        y_bw_full_fine = y_bw_fine;
        y_mw_full_raw_fine = y_mw_fine + y_wmap_blend_fine;

        if do_smooth_mwfull
            S_before = trapz(logx_fine, y_mw_full_raw_fine);
            kernel_m = ones(smooth_span_mwfull,1) / smooth_span_mwfull;
            y_mw_full_fine = conv(y_mw_full_raw_fine, kernel_m, 'same');
            y_mw_full_fine(y_mw_full_fine < 0) = 0;
            S_after = trapz(logx_fine, y_mw_full_fine);
            if S_after > 0
                y_mw_full_fine = y_mw_full_fine * (S_before / S_after);
            end
        else
            y_mw_full_fine = y_mw_full_raw_fine;
        end

        y_water_full_fine = y_bw_full_fine + y_mw_full_fine;
    end

    y_wmap_30       = interp1(logx_fine, y_wmap_blend_fine, logx, 'pchip', 0);
    y_mw_full_30    = interp1(logx_fine, y_mw_full_fine,    logx, 'pchip', 0);
    y_water_full_30 = interp1(logx_fine, y_water_full_fine, logx, 'pchip', 0);

    y_wmap_30(y_wmap_30 < 0)             = 0;
    y_mw_full_30(y_mw_full_30 < 0)       = 0;
    y_water_full_30(y_water_full_30 < 0) = 0;

    y_bw_full_30    = y_bw + y_first_peak_part;
    y_water_full_30 = y_water_full_30 + y_first_peak_part;

    Y_wmap(r,:)       = y_wmap_30';
    Y_bw_full(r,:)    = y_bw_full_30';
    Y_mw_full(r,:)    = y_mw_full_30';
    Y_water_full(r,:) = y_water_full_30';

    S_wmap_all(r)       = trapz(logx, y_wmap_30);
    S_water_full_all(r) = trapz(logx, y_water_full_30);
end

Tout = table(depth, poro, alpha_corr, RMSE_3, R2_3, ...
    water_right_limit_all, oil_right_edge_all, ...
    first_peak_filter_flag, first_peak_right_valley_all, ...
    'VariableNames', {'Depth', 'Porosity', 'AlphaCorr', 'RMSE3', 'R2_3', ...
    'WaterRightLimit_ms', 'OilRightEdge_ms', ...
    'FirstPeakFiltered', 'FirstPeakRightValley_ms'});

for k = 1:N
    Tout.(sprintf('RawT2_%02d',k)) = Y(:,k);
end

for k = 1:N
    Tout.(sprintf('FitT2_%02d',k)) = Y_fit(:,k);
end

for k = 1:N
    Tout.(sprintf('BW_%02d',k)) = Y_bw(:,k);
end

for k = 1:N
    Tout.(sprintf('MW_%02d',k)) = Y_mw(:,k);
end

for k = 1:N
    Tout.(sprintf('OIL_%02d',k)) = Y_oil(:,k);
end

for k = 1:N
    Tout.(sprintf('WMAP_%02d',k)) = Y_wmap(:,k);
end

for k = 1:N
    Tout.(sprintf('BWfull_%02d',k)) = Y_bw_full(:,k);
end

for k = 1:N
    Tout.(sprintf('MWfull_%02d',k)) = Y_mw_full(:,k);
end

for k = 1:N
    Tout.(sprintf('PureWater_%02d',k)) = Y_water_full(:,k);
end

writetable(Tout, outfile);

fprintf('\nDONE. Final smooth mapping finished.\n');
fprintf('Output saved to:\n%s\n', outfile);

sample_idx = round(nDepth/2);
if nDepth >= 1
    figure('Color','w');
    semilogx(x_exp, Y(sample_idx,:), 'k--', 'LineWidth', 1.8); hold on;
    semilogx(x_exp, Y_fit(sample_idx,:), 'r', 'LineWidth', 2.0);
    semilogx(x_exp, Y_bw(sample_idx,:), 'b:', 'LineWidth', 1.5);
    semilogx(x_exp, Y_mw(sample_idx,:), 'g:', 'LineWidth', 1.5);
    semilogx(x_exp, Y_oil(sample_idx,:), 'm:', 'LineWidth', 1.5);
    semilogx(x_exp, Y_wmap(sample_idx,:), 'Color', [1 0.4 0], 'LineStyle', '--', 'LineWidth', 1.8);
    semilogx(x_exp, Y_water_full(sample_idx,:), 'c-', 'LineWidth', 2.0);
    xlabel('T2 (ms)');
    ylabel('Amplitude');
    title(sprintf('Sample depth index = %d, Depth = %.3f', sample_idx, depth(sample_idx)));
    legend('Raw', 'Fit', 'Bound Water', 'Movable Water', 'Oil', 'Mapped Water', 'Pure Water', 'Location', 'best');
    grid on; box on;
end

figure('Color','w');
plot(alpha_corr, depth, 'b-', 'LineWidth', 1.8);
set(gca, 'YDir', 'reverse');
xlabel('Alpha correction');
ylabel('Depth');
title('Porosity-based correction factor');
grid on; box on;

function [y_work, y_keep, did_filter, valley_t2] = filter_first_peak_if_needed( ...
    y, x_t2, valley_limit_ms, smooth_span, min_height_ratio)

    y = y(:);
    x_t2 = x_t2(:);

    y_work = y;
    y_keep = zeros(size(y));
    did_filter = false;
    valley_t2 = NaN;

    if isempty(y) || max(y) <= 0
        return;
    end

    ys = y;
    smooth_span = max(1, round(smooth_span));
    if smooth_span > 1
        kernel = ones(smooth_span,1) / smooth_span;
        ys = conv(ys, kernel, 'same');
    end

    ymax = max(ys);
    peak_thr = min_height_ratio * ymax;

    is_peak = false(size(ys));
    for ii = 2:length(ys)-1
        is_peak(ii) = ys(ii) >= ys(ii-1) && ys(ii) > ys(ii+1) && ys(ii) >= peak_thr;
    end

    pk_idx = find(is_peak);

    if isempty(pk_idx)
        return;
    end

    pk1 = pk_idx(1);

    is_valley = false(size(ys));
    for ii = pk1+1:length(ys)-1
        is_valley(ii) = ys(ii) <= ys(ii-1) && ys(ii) < ys(ii+1);
    end

    valley_idx_list = find(is_valley);

    if ~isempty(valley_idx_list)
        v_idx = valley_idx_list(1);
    else
        next_pk = pk_idx(find(pk_idx > pk1, 1, 'first'));

        if ~isempty(next_pk) && next_pk > pk1
            [~, rel_idx] = min(ys(pk1:next_pk));
            v_idx = pk1 + rel_idx - 1;
        else
            return;
        end
    end

    valley_t2 = x_t2(v_idx);

    if valley_t2 < valley_limit_ms
        y_keep(1:v_idx) = y(1:v_idx);
        y_work(1:v_idx) = 0;
        did_filter = true;
    end
end
