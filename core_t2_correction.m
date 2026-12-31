clc; clear; close all;

[input_name, input_folder] = uigetfile( ...
    {'*.csv;*.txt;*.tsv;*.xlsx;*.xls', 'T2 谱数据文件'}, ...
    '选择岩心 T2 谱文件（第一列 T2/ms，第二列幅值）');
if isequal(input_name, 0)
    return;
end

input_path = fullfile(input_folder, input_name);
[~, ~, input_extension] = fileparts(input_path);
if any(strcmpi(input_extension, {'.csv', '.txt', '.tsv'}))
    spectrum = readmatrix(input_path, 'FileType', 'text');
else
    spectrum = readmatrix(input_path);
end

if size(spectrum, 2) ~= 2 || size(spectrum, 1) < 9 || any(~isfinite(spectrum(:)))
    error('输入文件必须包含两列有限数值（T2 毫秒、幅值），且至少有 9 行数据。');
end

[x_exp, row_order] = sort(spectrum(:, 1));
y_exp = spectrum(row_order, 2);
if x_exp(1) <= 0 || any(diff(x_exp) == 0)
    error('T2 必须为正数，且同一个 T2 时间值只能出现一次。');
end

y_exp(y_exp < 0) = 0;
logx = log10(x_exp);
Amax = max(y_exp);
if Amax <= 0
    error('谱幅值中必须至少有一个正值。');
end

gauss_log = @(A, mu, s, xlog) A .* exp(-0.5 * ((xlog - mu) ./ s).^2);

model_fun = @(p, xlog) ...
    gauss_log(p(1), p(2), p(3), xlog) + ...
    gauss_log(p(4), p(5), p(6), xlog) + ...
    gauss_log(p(7), p(8), p(9), xlog);

p0 = [ ...
0.95*Amax, log10(8),   0.40, ...
0.30*Amax, log10(60),  0.28, ...
0.20*Amax, log10(140), 0.25  ...
];

lb = [ ...
0, log10(0.3),  0.08, ...
0, log10(5),    0.08, ...
0, log10(25),   0.08  ...
];

ub = [ ...
2*Amax, log10(30),  0.90, ...
2*Amax, log10(120), 0.90, ...
2*Amax, log10(400), 0.90 ...
];

w = ones(size(y_exp));
w = w + 1.5 * (y_exp / max(y_exp));
sqrtw = sqrt(w);

obj_fun = @(p) sqrtw .* (model_fun(p, logx) - y_exp);

opts = optimset( ...
    'Display', 'iter', ...
    'MaxIter', 800, ...
    'TolFun', 1e-10, ...
    'TolX', 1e-10);

[p_fit, ~, ~] = lsqnonlin(obj_fun, p0, lb, ub, opts);

y_bw  = gauss_log(p_fit(1), p_fit(2), p_fit(3), logx);
y_mw  = gauss_log(p_fit(4), p_fit(5), p_fit(6), logx);
y_oil = gauss_log(p_fit(7), p_fit(8), p_fit(9), logx);

y_fit = y_bw + y_mw + y_oil;

rmse_3 = sqrt(mean((y_exp - y_fit).^2));
ss_res_3 = sum((y_exp - y_fit).^2);
ss_tot = sum((y_exp - mean(y_exp)).^2);

if ss_tot > 0
    R2_3 = 1 - ss_res_3 / ss_tot;
else
    R2_3 = NaN;
end

fprintf('\n=== 三组分拟合结果 ===\n');
fprintf('束缚水峰位 T2 = %.3f ms\n', 10^(p_fit(2)));
fprintf('可动水峰位 T2 = %.3f ms\n', 10^(p_fit(5)));
fprintf('油峰位     T2 = %.3f ms\n', 10^(p_fit(8)));
fprintf('RMSE = %.6e\n', rmse_3);
fprintf('R^2  = %.6f\n', R2_3);

S_bw = trapz(logx, y_bw);
S_mw = trapz(logx, y_mw);
S_o  = trapz(logx, y_oil);
S_all = S_bw + S_mw + S_o;

fprintf('\n=== 合谱三组分面积占比（logT2）===\n');
fprintf('束缚水 = %.2f%%\n', 100*S_bw/S_all);
fprintf('可动水 = %.2f%%\n', 100*S_mw/S_all);
fprintf('油     = %.2f%%\n', 100*S_o/S_all);

oil_to_water_shift = 0.01;
water_broaden_factor = 0.85;
bw_recover_ratio = 0.00;
do_smooth = false;
smooth_span = 5;

use_auto_right_limit = false;
manual_water_right_limit = 150;
water_right_sharp = 8.0;

oil_sum = sum(y_oil);

if oil_sum <= 0
    error('拟合得到的油谱全为0，无法反推纯水谱。');
end

mu_oil = sum(logx .* y_oil) / oil_sum;
sigma_oil = sqrt(sum(((logx - mu_oil).^2) .* y_oil) / oil_sum);

mu_water_eq = mu_oil + oil_to_water_shift;
sigma_water_eq = max(0.06, sigma_oil * water_broaden_factor);

fprintf('\n=== 油谱映射参数 ===\n');
fprintf('油峰等效中心   = %.4f (log10T2), 对应 %.3f ms\n', mu_oil, 10^mu_oil);
fprintf('水峰映射中心   = %.4f (log10T2), 对应 %.3f ms\n', mu_water_eq, 10^mu_water_eq);
fprintf('油峰等效宽度   = %.4f\n', sigma_oil);
fprintf('水峰映射宽度   = %.4f\n', sigma_water_eq);

if use_auto_right_limit
    idx_oil = find(y_oil > 0.02 * max(y_oil));
    if ~isempty(idx_oil)
        water_right_limit = x_exp(idx_oil(end)) * 1.10;
    else
        water_right_limit = manual_water_right_limit;
    end
else
    water_right_limit = manual_water_right_limit;
end

fprintf('长T2右边界     = %.3f ms\n', water_right_limit);

y_water_from_oil = zeros(size(y_oil));
sigma_base = max(0.04, sigma_oil);
max_ratio = 0.50;
peak_oil = max(y_oil);
peak_wmap = max(y_water_from_oil);

if peak_wmap > max_ratio * peak_oil
    y_water_from_oil = y_water_from_oil * (max_ratio * peak_oil / peak_wmap);
end
for i = 1:length(x_exp)
    if y_oil(i) > 0
        mu_i = logx(i);
        mu_i_new = mu_i + oil_to_water_shift;
        sigma_i_new = max(0.04, sigma_base * water_broaden_factor);

        y_water_from_oil = y_water_from_oil + ...
            y_oil(i) * exp(-0.5 * ((logx - mu_i_new) ./ sigma_i_new).^2);
    end
end

S_tmp = trapz(logx, y_water_from_oil);
if S_tmp > 0
    y_water_from_oil = y_water_from_oil * (S_o / S_tmp);
end

y_water_from_oil(isnan(y_water_from_oil)) = 0;
y_water_from_oil(isinf(y_water_from_oil)) = 0;
right_window = 1 ./ (1 + exp((logx - log10(water_right_limit)) * water_right_sharp));
y_water_from_oil = y_water_from_oil .* right_window;

if do_smooth
    kernel = ones(smooth_span,1) / smooth_span;
    y_water_from_oil = conv(y_water_from_oil, kernel, 'same');
end

y_water_from_oil(y_water_from_oil < 0) = 0;

y_bw_full = y_bw * (1 + bw_recover_ratio);
y_mw_full = y_mw + y_water_from_oil;
y_water_full = y_bw_full + y_mw_full;

S_bw_full = trapz(logx, y_bw_full);
S_mw_res  = trapz(logx, y_mw);
S_mw_add  = trapz(logx, y_water_from_oil);
S_mw_full = trapz(logx, y_mw_full);
S_water_full = trapz(logx, y_water_full);

fprintf('\n=== 假想纯水谱组成（logT2面积）===\n');
fprintf('恢复后束缚水    = %.2f%%\n', 100*S_bw_full/S_water_full);
fprintf('残余可动水      = %.2f%%\n', 100*S_mw_res/S_water_full);
fprintf('油映射补偿水    = %.2f%%\n', 100*S_mw_add/S_water_full);

fprintf('\n=== 假想纯水二组分面积占比（logT2）===\n');
fprintf('束缚水 = %.2f%%\n', 100*S_bw_full/(S_bw_full+S_mw_full));
fprintf('可动水 = %.2f%%\n', 100*S_mw_full/(S_bw_full+S_mw_full));

fprintf('\n=== 诊断信息 ===\n');
fprintf('bw_recover_ratio      = %.3f\n', bw_recover_ratio);
fprintf('oil_to_water_shift    = %.3f\n', oil_to_water_shift);
fprintf('water_broaden_factor  = %.3f\n', water_broaden_factor);
fprintf('use_auto_right_limit  = %d\n', use_auto_right_limit);
fprintf('water_right_limit     = %.3f ms\n', water_right_limit);

if 10^mu_water_eq > water_right_limit
    fprintf('提醒：映射水峰中心已经接近或超过右边界，请适当减小 oil_to_water_shift。\n');
end

if p_fit(8) <= p_fit(5)
    fprintf('提醒：拟合得到的油峰没有明显位于可动水右侧，三组分可分性较弱。\n');
end

figure('Color','w');
semilogx(x_exp, y_exp, 'k--', 'LineWidth', 1.8); hold on;
semilogx(x_exp, y_fit, 'r', 'LineWidth', 2.2);
semilogx(x_exp, y_bw, 'b:', 'LineWidth', 1.8);
semilogx(x_exp, y_mw, 'g:', 'LineWidth', 1.8);
semilogx(x_exp, y_oil, 'm:', 'LineWidth', 1.8);

xlabel('T2 (ms)');
ylabel('Amplitude');
title('合谱三组分约束拟合');
legend('原合谱', '拟合总谱', '束缚水', '可动水', '油', 'Location', 'best');
grid on; box on;

figure('Color','w');
semilogx(x_exp, y_exp, 'k--', 'LineWidth', 1.8); hold on;
semilogx(x_exp, y_water_full, 'r', 'LineWidth', 2.2);
semilogx(x_exp, y_bw_full, 'b:', 'LineWidth', 1.8);
semilogx(x_exp, y_mw_full, 'g:', 'LineWidth', 1.8);
semilogx(x_exp, y_oil, 'm:', 'LineWidth', 1.5);
semilogx(x_exp, y_water_from_oil, 'c-.', 'LineWidth', 1.8);

xlabel('T2 (ms)');
ylabel('Amplitude');
title('原合谱与假想纯水谱对比（带长T2截断约束）');
legend('原合谱', '假想纯水谱', '恢复后束缚水', '纯水下可动水', ...
       '原油组分', '油映射补偿水', 'Location', 'best');
grid on; box on;

figure('Color','w');
semilogx(x_exp, y_water_full, 'r', 'LineWidth', 2.2); hold on;
semilogx(x_exp, y_bw_full, 'b:', 'LineWidth', 1.8);
semilogx(x_exp, y_mw_full, 'g:', 'LineWidth', 1.8);

xlabel('T2 (ms)');
ylabel('Amplitude');
title('假想纯水二组分谱（带长T2截断约束）');
legend('假想纯水总谱', '束缚水', '可动水', 'Location', 'best');
grid on; box on;

out = [x_exp, ...
       y_exp, ...
       y_fit, ...
       y_bw, ...
       y_mw, ...
       y_oil, ...
       y_water_full, ...
       y_bw_full, ...
       y_water_from_oil, ...
       y_mw_full];

[output_name, output_folder] = uiputfile( ...
    {'*.tsv', '制表符分隔文件 (*.tsv)'}, ...
    '保存岩心 T2 谱校正结果', ...
    fullfile(input_folder, 'core_t2_corrected.tsv'));
if isequal(output_name, 0)
    return;
end

output_path = fullfile(output_folder, output_name);
if strcmpi(input_path, output_path)
    error('请选择与输入文件不同的输出文件。');
end

dlmwrite(output_path, out, 'delimiter', '\t', 'precision', 10);
fprintf('\n结果已导出到 %s\n', output_path);
