function out = est_source_num(R_hat, N_eff)
% EST_SOURCE_NUM 第3章 3.6.5节 AIC 与 MDL 信号源个数估计准则（纯手写实现）
% 严格遵循PPT P147-P148 公式:
%   AIC(k) = -2 * (M-k) * N * ln( g_k / a_k ) + 2*k*(2*M - k)
%   MDL(k) = -(M-k) * N * ln( g_k / a_k ) + (k/2)*(2*M - k)*ln(N)
%   其中 g_k, a_k 分别为后 M-k 个最小特征值的几何平均与算术平均
% 输入:
%   R_hat - 样本相关矩阵 (M x M)；由一维序列滑窗构造时应保证快拍数 L = N - M + 1 >= M，
%           否则 R_hat 秩亏产生的零特征值被钳位至 1e-15 会扭曲对数似然项
%   N_eff - 有效观测快拍数（对滑窗协方差矩阵统一取 N_eff = L = N - M + 1，对应讲义 P147-P148 中的 N）
% 输出 out 包含:
%   K_aic, K_mdl - 估计的信号源个数
%   aic_vals     - k = 0..M-1 的 AIC 代价曲线
%   mdl_vals     - k = 0..M-1 的 MDL 代价曲线
%   eigvals      - 降序排列的特征值

    R_hat = 0.5 * (R_hat + R_hat');
    M = size(R_hat, 1);
    eigvals = sort(real(eig(R_hat)), 'descend');
    eigvals = max(eigvals, 1e-15);

    aic_vals = zeros(1, M);
    mdl_vals = zeros(1, M);

    for k = 0:(M - 1)
        q = M - k; % 噪声子空间维数
        lam_tail = eigvals(k + 1 : M);
        % 对数稳健形式避免大指数运算下溢
        log_geom = mean(log(lam_tail));
        log_arith = log(mean(lam_tail));
        ll_term = q * N_eff * (log_geom - log_arith); % <= 0

        aic_vals(k + 1) = -2 * ll_term + 2 * k * (2 * M - k);
        mdl_vals(k + 1) = -ll_term + 0.5 * k * (2 * M - k) * log(N_eff);
    end

    [~, idx_aic] = min(aic_vals);
    [~, idx_mdl] = min(mdl_vals);

    out.K_aic = idx_aic - 1;
    out.K_mdl = idx_mdl - 1;
    out.aic_vals = aic_vals;
    out.mdl_vals = mdl_vals;
    out.eigvals = eigvals;
end
