function res = step05_paper_irfs(base_model, cfg)
% STEP05_PAPER_IRFS Compute 15-panel GIRFs for Rf, productivity, and export shocks.
%
% Purpose:
%   Refactored replacement for `GetIRFDollarPaper.m` and `PlotIrfPaper.m`.
%   Computes 40-quarter Generalized IRFs to 1-s.d. shocks in foreign
%   interest rates (`e_Rf`), TFP (`e_z`), and export demand (`e_x`),
%   comparing Benchmark vs. No Dollarization, and saves the three portrait
%   appendix/paper IRF PDFs.
%
% Inputs:
%   base_model [struct] - Compiled model struct.
%   cfg        [struct] - Configuration struct from config_replication().
%
% Outputs:
%   res [1x3 struct] - IRF series structs for e_Rf, e_z, and e_x.
%   Files written:
%     - output/figures/irfRf.pdf, irfz.pdf, irfx.pdf

    p0 = base_model.params;
    id = base_model.idx.endo;
    nt = cfg.girf.horizon_std;
    tt = 1:nt;

    shock_names = {'e_Rf', 'e_z', 'e_x'};
    fig_files   = {'irfRf.pdf', 'irfz.pdf', 'irfx.pdf'};

    % Resolve Benchmark and No-Dollarization regimes once (eliminates 3x redundant solves)
    models = cell(1, 2);
    ss_all = zeros(base_model.M_.endo_nbr, 2);
    for j = 1:2
        if j == 1
            upd = struct('eps2', 0, 'fbar', p0.fbar, 'dbar', p0.dbar);
        else
            upd = struct('eps2', 0, 'fbar', 0, 'dbar', p0.dbar + p0.fbar);
        end
        [models{j}, info] = hhdoll.model.resolve(base_model, upd);
        assert(info(1) == 0, 'step05: resolve failed for j=%d', j);
        ss_all(:, j) = hhdoll.sim.stochastic_steady_state(models{j}, cfg.burn.policy);
    end

    for s_idx = 1:3
        r = struct();
        r.shock_name = shock_names{s_idx};
        r.tt = tt;

        for j = 1:2
            ss = ss_all(:, j);
            girf_opts = struct( ...
                'seed', cfg.seeds.girf_paper + 10 * s_idx + j, ...
                'batch_size', cfg.girf.batch_size);
            IRF = hhdoll.sim.compute_girf(models{j}, ss, shock_names{s_idx}, 1.0, ...
                nt, cfg.girf.draws_standard, girf_opts);

            r.irf_raw(:, :, j) = IRF;

            Y  = IRF(id.Y, :);     Yss  = ss(id.Y);
            C  = IRF(id.C, :);     Css  = ss(id.C);
            S  = IRF(id.S, :);     Sss  = ss(id.S);
            L  = IRF(id.lh, :);    Lss  = ss(id.lh);
            N  = IRF(id.N, :);     Nss  = ss(id.N);
            Q  = IRF(id.Q, :);     Qss  = ss(id.Q);
            Lf = IRF(id.L_f, :);   Lfss = ss(id.L_f);
            Ld = IRF(id.L_d, :);   Ldss = ss(id.L_d);
            K  = IRF(id.K, :);     Kss  = ss(id.K);
            th = IRF(id.theta, :); thss = ss(id.theta);
            d  = IRF(id.d, :);     dss  = ss(id.d);
            f  = IRF(id.f, :);     fss  = ss(id.f);
            R  = IRF(id.R, :);
            x  = IRF(id.x, :);     xss  = ss(id.x);
            z  = IRF(id.z, :);     zss  = ss(id.z);
            NX = IRF(id.NX, :);
            Rf = IRF(id.Rf, :);
            I  = IRF(id.I, :);     Iss  = ss(id.I);

            Levss = Lfss * thss + (1 - thss) * Ldss;
            % Preserves legacy GetIRFDollarPaper.m lines 109-113 asset-weighted credit share
            bfss = Lfss * thss * Nss;
            bf   = (Lf + Lfss) .* (th + thss) .* (N + Nss);
            bLss = Ldss * (1 - thss) * Nss;
            bL   = (Ld + Ldss) .* (1 - th - thss) .* (N + Nss);

            r.Rf                    = Rf;
            r.xirf                  = log(x + xss) - log(xss);
            r.zirf                  = log(z + zss) - log(zss);
            r.Cirf(j, :)            = log(C + Css) - log(Css);
            r.Yirf(j, :)            = log(Y + Yss) - log(Yss);
            r.NXirf(j, :)           = NX ./ Yss;
            r.Iirf(j, :)            = log(I + Iss) - log(Iss);
            r.Sirf(j, :)            = log(S + Sss) - log(Sss);
            r.Nirf(j, :)            = log(N + Nss) - log(Nss);
            r.Qirf(j, :)            = log(Q + Qss) - log(Qss);
            r.Lirf(j, :)            = log(L + Lss) - log(Lss);
            r.Levirf(j, :)          = log((Lf + Lfss) .* (th + thss) + (Ld + Ldss) .* (1 - th - thss)) - log(Levss);
            r.Kirf(j, :)            = log(K + Kss) - log(Kss);
            r.Dollarirf(j, :)       = (f + fss) ./ (f + fss + d + dss) - fss / (fss + dss);
            r.Savirf(j, :)          = log(f + fss + d + dss) - log(fss + dss);
            r.Rirf(j, :)            = R;
            r.CreditDollarIrf(j, :) = bf ./ (bf + bL) - bfss / (bfss + bLss);
            r.Laborirf(j, :)        = log(L + Lss) - log(Lss);
        end

        if cfg.save_figures
            hhdoll.plot.plot_irf_paper(r, shock_names{s_idx}, ...
                fullfile(cfg.paths.output_figures, fig_files{s_idx}));
        end

        if s_idx == 1
            res = r;
        else
            res(s_idx) = r;
        end
    end
end
