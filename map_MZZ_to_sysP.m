function [sysP, P, info] = map_MZZ_to_sysP(M)
% map_MZZ_to_sysP
% 将“马召召：含电磁分流阻尼双层准零刚度隔振系统”论文中的参数
% 映射为你当前代码使用的 11 参数：
% sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma, ga2]
%
% 你当前 nondim_temp2.m 的关键对应（机械部分）：
%   上层： (be1 + al1)*(x1-x2) + ga1*(x1-x2)^3
%   下层： be2*x2 + ga2*x2^3 + 2*mu*ze1*x2'
%
% M 允许两种输入方式：
%  A) 直接给已计算好的 alpha/gamma（最稳妥）：
%     M.mu, M.zeta2, M.alpha1, M.gamma1, M.alpha2, M.gamma2
%  B) 给几何与刚度比，由本函数内部 compute_AG_from_geometry() 计算：
%     M.mu, M.zeta2, M.l, M.Kh1, M.Kh2, M.Kv2  (以及论文需要的其它量)
%     !!! 你需要把论文中的 alpha/gamma 公式粘到 compute_AG_from_geometry() 里 !!!
%
% 电路部分（ESD 分流）与你 VCM-NIC/RLC 的 (lam, kap_e, kap_c, sigma) 不是同一套归一化；
% 因此本函数默认先给 lam=0, kap_e=kap_c=sigma=0（纯机械验证/对标 QZS 结构）。
%
% 输出：
%  sysP : 11x1 数组，可直接喂给 FRF / L1 / backward sweep
%  P    : 与 sysP 一致的结构体
%  info : 映射说明（字符串）

    arguments
        M struct
    end

    % ---------- 0) 必要项 ----------
    mustHave(M, "mu");
    mustHave(M, "zeta2");   % 论文里的“下层对地阻尼比”，你代码里 ze1 对应它

    mu    = M.mu;
    zeta2 = M.zeta2;

    % ---------- 1) 取得 alpha/gamma ----------
    if isfield(M,'alpha1') && isfield(M,'gamma1') && isfield(M,'alpha2') && isfield(M,'gamma2')
        a1 = M.alpha1; g1 = M.gamma1;
        a2 = M.alpha2; g2 = M.gamma2;
        how = "direct alpha/gamma";
    else
        % 用几何与刚度比推导 alpha/gamma（需要你把论文公式贴进子函数）
        mustHave(M, "l");
        mustHave(M, "Kh1");
        mustHave(M, "Kh2");
        mustHave(M, "Kv2");
        [a1,g1,a2,g2] = compute_AG_from_geometry(M);
        how = "from geometry+stiffness ratios";
    end

    % ---------- 2) 映射到你代码的参数 ----------
    % 你代码里上层线性项是 (be1+al1)*(x1-x2)
    % 推荐做法：固定 be1=1（基准层间线性刚度归一化），把论文 alpha1 当作 al1
    be1 = 1.0;
    al1 = a1;     % 论文的“上层等效线性项” -> 你的 al1
    ga1 = g1;     % 论文的“上层三次项”     -> 你的 ga1

    % 下层对地线性/三次项
    be2 = a2;     % 论文的“下层等效线性系数” -> 你的 be2
    ga2 = g2;     % 论文的“下层三次项”       -> 你的 ga2

    % 下层对地阻尼：你的代码是 2*mu*ze1*x2'，对应经典形式 2*mu*zeta2*x2'
    ze1 = zeta2;

    % 电路/耦合：先置零（纯机械验证）
    lam   = 0.0;
    kap_e = 0.0;
    kap_c = 0.0;
    sigma = 0.0;

    % ---------- 3) 输出 ----------
    P.be1 = be1;
    P.be2 = be2;
    P.mu  = mu;
    P.al1 = al1;
    P.ga1 = ga1;
    P.ze1 = ze1;
    P.lam   = lam;
    P.kap_e = kap_e;
    P.kap_c = kap_c;
    P.sigma = sigma;
    P.ga2 = ga2;

    sysP = [P.be1, P.be2, P.mu, P.al1, P.ga1, P.ze1, P.lam, P.kap_e, P.kap_c, P.sigma, P.ga2].';

    info = sprintf([ ...
        "Mapped MZZ -> sysP using %s.\n" ...
        "be1 fixed to 1.0, al1=alpha1, ga1=gamma1, be2=alpha2, ga2=gamma2, ze1=zeta2.\n" ...
        "Circuit terms set to zero (lam=kap_e=kap_c=sigma=0)."], how);

end


% ======================== helper: required field =========================
function mustHave(M, name)
    if ~isfield(M, name)
        error("map_MZZ_to_sysP:MissingField", ...
              "Input struct M must contain field '%s'.", name);
    end
end


% ================= helper: compute alpha/gamma from geometry =============
function [alpha1,gamma1,alpha2,gamma2] = compute_AG_from_geometry(M)
% 在这里把论文中的 alpha/gamma 公式粘进去即可自动映射。
%
% 你一般会有：l=a/L, 以及刚度比 Kh1, Kh2, Kv2 (都以 kv1 为基准)
% 注意：不同论文的 alpha/gamma 定义会有细微差异（例如是否把“基准1”拆成 be1+al1）。
% 你要保证输出的 alpha1/alpha2 是“出现在方程里的总线性系数”，
% 即上层项应该对应你代码里的 (be1+al1)，下层项应该对应 be2。

    l   = M.l;
    Kh1 = M.Kh1;
    Kh2 = M.Kh2;
    Kv2 = M.Kv2;

    %#ok<NASGU>
    % 你可能还需要：delta = sqrt(1-l^2) 或者某个预紧/几何参数
    % 也可能需要把 Kv2/Kh2 组合成下层等效线性项等。

    % ----------------------------
    % !!! 在这里粘贴论文原始定义 !!!
    % ----------------------------
    % 下面先给占位符，防止你忘了填就跑：
    error("compute_AG_from_geometry:NotImplemented", ...
        ["你选择了 'from geometry+stiffness ratios' 模式，但还没把论文里的 alpha/gamma 公式粘进来。\n" ...
         "请在 compute_AG_from_geometry() 中，根据 M.l, M.Kh1, M.Kh2, M.Kv2 写出 alpha1,gamma1,alpha2,gamma2。"]);

    % alpha1 = ...;
    % gamma1 = ...;
    % alpha2 = ...;
    % gamma2 = ...;
end
