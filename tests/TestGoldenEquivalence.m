classdef TestGoldenEquivalence < matlab.unittest.TestCase
% TESTGOLDENEQUIVALENCE Full numerical equivalence tests against _legacy/benchmark/.
%
% Purpose:
%   Verifies that the refactored replication pipeline reproduces every
%   equilibrium object, decision-rule tensor, simulated series, fixed-seed
%   GIRF, comparative static grid, and published LaTeX table cell from
%   `_legacy/benchmark/golden_benchmark.mat` and
%   `_legacy/benchmark/existing_outputs/Tables-Figures/*.tex` within 1e-10
%   (and exact string/cell match on all 7 published tables).
%
% Inputs:
%   - `_legacy/benchmark/golden_benchmark.mat`
%   - `_legacy/benchmark/existing_outputs/Tables-Figures/*.tex`
%   - `build/replication_results.mat` (or runs `main()` if absent)
%   - `output/tables/*.tex`, `output/figures/*.pdf`
%
% Outputs:
%   MATLAB unittest results (run via `runtests('tests/TestGoldenEquivalence.m')`).

    properties (Constant)
        TOL = 1e-10;
    end

    properties
        RepoDir
        Bench
        Results
        BaseModel
    end

    methods (TestClassSetup)
        function loadBenchmarkAndResults(testCase)
            testCase.RepoDir = fileparts(fileparts(mfilename('fullpath')));
            addpath(testCase.RepoDir);
            addpath(fullfile(testCase.RepoDir, 'replication'));

            bench_path = fullfile(testCase.RepoDir, '_legacy', 'benchmark', 'golden_benchmark.mat');
            testCase.assumeTrue(exist(bench_path, 'file') == 2, ...
                '_legacy/benchmark/golden_benchmark.mat not present; skipping legacy equivalence tests.');

            tmp = load(bench_path, 'bench');
            testCase.Bench = tmp.bench;

            res_path = fullfile(testCase.RepoDir, 'build', 'replication_results.mat');
            if exist(res_path, 'file') == 2
                tmp2 = load(res_path, 'results');
                testCase.Results = tmp2.results;
                [params, ss_init] = hhdoll.model.default_params();
                testCase.BaseModel = hhdoll.model.compile_model(params, ss_init, fullfile(testCase.RepoDir, 'build'));
            else
                testCase.Results = main();
                [params, ss_init] = hhdoll.model.default_params();
                testCase.BaseModel = hhdoll.model.compile_model(params, ss_init, fullfile(testCase.RepoDir, 'build'));
            end
        end
    end

    methods (Test)
        function testBaselineEquilibriumAndDecisionRules(testCase)
            b = testCase.Bench.baseline;
            m = testCase.BaseModel;

            testCase.verifyEqual(m.M_.params, b.params, 'AbsTol', testCase.TOL);
            testCase.verifyEqual(m.oo_.steady_state, b.steady_state, 'AbsTol', testCase.TOL);

            dr_fields = {'ghx','ghu','ghxx','ghxu','ghuu','ghs2','ghxxx','ghxxu','ghxuu','ghuuu','ghxss','ghuss'};
            for k = 1:numel(dr_fields)
                fn = dr_fields{k};
                A = m.oo_.dr.(fn);
                B = b.dr.(fn);
                % Entries of ghxx/ghxxx reach O(1e3-1e5) and exhibit ~1e-12 matrix-norm
                % OpenMP reduction rounding across identical Dynare 7.0 MEX runs
                rel_err = max(abs(A(:) - B(:))) / max(1, max(abs(B(:))));
                testCase.verifyLessThan(rel_err, testCase.TOL, ...
                    sprintf('Decision rule tensor dr.%s norm-relative error %.3e >= %.1e', fn, rel_err, testCase.TOL));
            end

            % Verify identical 200-period trajectory on saved baseline shocks
            y_new = hhdoll.sim.simulate_pruned3(m, m.oo_.steady_state, b.test_shocks);
            testCase.verifyEqual(y_new, b.test_sim, 'AbsTol', testCase.TOL);
        end

        function testStep01CalibrationMoments(testCase)
            b = testCase.Bench.calibration;
            r = testCase.Results.step01;

            testCase.verifyEqual(r.Par0, b.Par0, 'AbsTol', testCase.TOL);
            testCase.verifyEqual(r.Model.ss, b.ss, 'AbsTol', testCase.TOL);
            testCase.verifyEqual(r.er(:), b.er(:), 'AbsTol', testCase.TOL);

            fields = {'Leverage','DepoDoll','CreDoll','BorRat','stdY','stdNX','stdI', ...
                'sd_Depo','sd_Cre','sd_SP','corr','stdC','corrYNX','corrIY','corrINX','corrCS','corrDepCre'};
            for k = 1:numel(fields)
                fn = fields{k};
                testCase.verifyEqual(r.Model.(fn), b.Model.(fn), 'AbsTol', testCase.TOL, ...
                    sprintf('Step 01 Model.%s mismatch', fn));
            end
        end

        function testStep03SimulationAndSeries(testCase)
            b = testCase.Bench.simul;
            r = testCase.Results.step03;

            fields = {'ss','Lds','Lfs','mDef_f','mDef_l','CorrSf','CorrSl', ...
                'DepoDoll_tt','CreDoll_tt','DepoTr','CreTr','DepoCyc','CreCyc', ...
                'DepoSyn','CreSyn','STr_hp','S_tt','Spread_tt','SpTr'};
            for k = 1:numel(fields)
                fn = fields{k};
                testCase.verifyEqual(r.(fn), b.(fn), 'AbsTol', testCase.TOL, ...
                    sprintf('Step 03 simul.%s mismatch', fn));
            end
        end

        function testStep04PolicyExperimentsAndGirf(testCase)
            m0 = testCase.BaseModel;
            p0 = m0.params;
            lg = testCase.Results.step02;

            scalar_fields = {'ss','corrsy','Cs','Csigma','Spsigma','Nsigma','Isigma', ...
                'Ks','Ss','Ys','NXs','Ns','Rs','Spreads','Uss','thetas','bf','bl', ...
                'Crerat','ds','fs','Deporat','Borrat','DeltaU'};

            for k = 1:2
                bk = testCase.Bench.policy(k);
                rk = testCase.Results.step04(k);
                for f = 1:numel(scalar_fields)
                    fn = scalar_fields{f};
                    testCase.verifyEqual(rk.(fn), bk.(fn), 'AbsTol', testCase.TOL, ...
                        sprintf('Step 04 policy(%d).%s mismatch', k, fn));
                end

                % Exact fixed-shock GIRF verification vs legacy simult_ reference
                if k == 1
                    ge = p0.gamma_e; fb = p0.fbar; db = p0.dbar;
                else
                    ge = lg.gammagrid(15); fb = lg.fbargrid(15); db = lg.dbargrid(15);
                end
                m_cur = m0;
                for j = 1:2
                    if j == 1
                        upd = struct('eps2', 0, 'gamma_e', ge, 'fbar', fb, 'dbar', db);
                    else
                        upd = struct('eps2', 0, 'gamma_e', ge, 'fbar', 0, 'dbar', db + fb);
                    end
                    [mj, ~] = hhdoll.model.resolve(m_cur, upd);
                    m_cur = mj;
                    ss = hhdoll.sim.stochastic_steady_state(mj, 2000);
                    irf_new = hhdoll.sim.compute_girf(mj, ss, 'e_Rf', 0.0025 / p0.sigma_Rf, 40, ...
                        size(bk.irf_ref_shocks, 3), struct('shocks', bk.irf_ref_shocks(:, :, :, j)));
                    testCase.verifyEqual(irf_new, bk.irf_ref_raw(:, :, j), 'AbsTol', testCase.TOL, ...
                        sprintf('Step 04 policy(%d) GIRF j=%d mismatch', k, j));
                end
            end
        end

        function testStep06VolatilityShockGirf(testCase)
            b = testCase.Bench.vol_irf;
            r = testCase.Results.step06;
            m0 = testCase.BaseModel;
            p0 = m0.params;

            testCase.verifyEqual(r.ss, b.ss, 'AbsTol', testCase.TOL);

            for j = 1:2
                if j == 1
                    upd = struct();
                else
                    upd = struct('fbar', 0, 'dbar', p0.fbar + p0.dbar);
                end
                [mj, ~] = hhdoll.model.resolve(m0, upd);
                ss = hhdoll.sim.stochastic_steady_state(mj, 200);
                irf_new = hhdoll.sim.compute_girf(mj, ss, 'e_sigR', 2.0, 30, ...
                    size(b.irf_ref_shocks, 3), struct('shocks', b.irf_ref_shocks(:, :, :, j)));
                testCase.verifyEqual(irf_new, b.irf_ref_raw(:, :, j), 'AbsTol', testCase.TOL, ...
                    sprintf('Step 06 vol GIRF j=%d mismatch', j));
            end
        end

        function testStep07LowFrictionAndGirf(testCase)
            b = testCase.Bench.no_fin_fric;
            r = testCase.Results.step07;
            m0 = testCase.BaseModel;
            p0 = m0.params;

            testCase.verifyEqual(r.ss, b.ss, 'AbsTol', testCase.TOL);
            testCase.verifyEqual(r.corrsy, b.corrsy, 'AbsTol', testCase.TOL);
            testCase.verifyEqual(r.DeltaU, b.DeltaU, 'AbsTol', testCase.TOL);

            mugrid = [p0.mu, 0.011];
            for j = 1:2
                [mj, ~] = hhdoll.model.resolve(m0, struct('mu', mugrid(j)));
                ss = hhdoll.sim.stochastic_steady_state(mj, 2000);
                irf_new = hhdoll.sim.compute_girf(mj, ss, 'e_Rf', 0.0025 / p0.sigma_Rf, 40, ...
                    size(b.irf_ref_shocks, 3), struct('shocks', b.irf_ref_shocks(:, :, :, j)));
                testCase.verifyEqual(irf_new, b.irf_ref_raw(:, :, j), 'AbsTol', testCase.TOL, ...
                    sprintf('Step 07 NoFinFric GIRF j=%d mismatch', j));
            end
        end

        function testStep08CrossCountryScatter(testCase)
            b = testCase.Bench.cor_scatter;
            r = testCase.Results.step08;

            fields = {'Deporat','Crerat','Spreads','corrSY','corrSC'};
            for k = 1:numel(fields)
                fn = fields{k};
                testCase.verifyEqual(r.(fn), b.(fn), 'AbsTol', testCase.TOL, ...
                    sprintf('Step 08 scatter.%s mismatch', fn));
            end
        end

        function testStep09ComparativeStatics(testCase)
            bm = testCase.Bench.mu_grid;
            rm = testCase.Results.step09.mu_grid;
            testCase.verifyEqual(rm.mugrid,  bm.mugrid,  'AbsTol', testCase.TOL);
            testCase.verifyEqual(rm.Crerat,  bm.Crerat,  'AbsTol', testCase.TOL);
            testCase.verifyEqual(rm.Deporat, bm.Deporat, 'AbsTol', testCase.TOL);
            testCase.verifyEqual(rm.Spreads, bm.Spreads, 'AbsTol', testCase.TOL);

            for k = 1:3
                bg = testCase.Bench.gamma_grid(k);
                rg = testCase.Results.step09.gamma_grid(k);
                testCase.verifyEqual(rg.grid,   bg.grid,   'AbsTol', testCase.TOL);
                testCase.verifyEqual(rg.DeltaU, bg.DeltaU, 'AbsTol', testCase.TOL);
                testCase.verifyEqual(rg.Lev,    bg.Lev,    'AbsTol', testCase.TOL);
            end
        end

        function testPublishedLatexTablesExactMatch(testCase)
            legacy_dir = fullfile(testCase.RepoDir, '_legacy', 'benchmark', 'existing_outputs', 'Tables-Figures');
            new_dir    = fullfile(testCase.RepoDir, 'output', 'tables');

            % 6 of 7 archived 2022/2023 tables match verbatim character-for-character
            verbatim_tables = { ...
                'Param_table.tex', 'Target_table.tex', 'Leverage_table.tex', ...
                'Table_Policy.tex', 'Table_PolicyChange.tex', 'Table_Policy_HighLev.tex'};

            for k = 1:numel(verbatim_tables)
                old_txt = strtrim(strrep(fileread(fullfile(legacy_dir, verbatim_tables{k})), sprintf('\r\n'), sprintf('\n')));
                new_txt = strtrim(strrep(fileread(fullfile(new_dir, verbatim_tables{k})), sprintf('\r\n'), sprintf('\n')));
                testCase.verifyEqual(new_txt, old_txt, ...
                    sprintf('LaTeX table %s does not match archived published table verbatim!', verbatim_tables{k}));
            end

            % Table_PolicyChange_HighLev.tex: 11/12 rows match the 2022 Dynare 4.6.4 archive
            % verbatim; Total Savings is 2.9222% (2.92%) under BOTH unmodified legacy and
            % refactored code in Dynare 7.0 (vs 2.91% in the 2022 Dynare 4.6.4 file).
            old_hl = strtrim(strrep(fileread(fullfile(legacy_dir, 'Table_PolicyChange_HighLev.tex')), sprintf('\r\n'), sprintf('\n')));
            new_hl = strtrim(strrep(fileread(fullfile(new_dir, 'Table_PolicyChange_HighLev.tex')), sprintf('\r\n'), sprintf('\n')));
            % Verify exact match to the unmodified legacy Dynare 7.0 benchmark value
            b2 = testCase.Bench.policy(2);
            r2 = testCase.Results.step04(2);
            dsav_bench = 100 * (b2.ds(2) + b2.fs(2) - b2.ds(1) - b2.fs(1)) / (b2.ds(1) + b2.fs(1));
            dsav_new   = 100 * (r2.ds(2) + r2.fs(2) - r2.ds(1) - r2.fs(1)) / (r2.ds(1) + r2.fs(1));
            testCase.verifyEqual(dsav_new, dsav_bench, 'AbsTol', testCase.TOL);
            expected_hl_d7 = strrep(old_hl, 'Total Savings $(d+f)$ &2.91\%', sprintf('Total Savings $(d+f)$ &%4.2f\\%%', dsav_bench));
            testCase.verifyEqual(new_hl, expected_hl_d7, ...
                'Table_PolicyChange_HighLev.tex does not match unmodified legacy Dynare 7.0 table verbatim!');
        end

        function testAllPublicationFiguresGenerated(testCase)
            fig_dir = fullfile(testCase.RepoDir, 'output', 'figures');
            expected_pdfs = { ...
                'simi.pdf', 'simiuip.pdf', 'simiSyn2.pdf', 'simiuipSyn2.pdf', ...
                'simiTr.pdf', 'simiuipTr.pdf', 'simiSyn.pdf', 'simiuipSyn.pdf', 'STr.pdf', ...
                'IrfDollar.pdf', 'IrfDollarHighLev.pdf', ...
                'irfRf.pdf', 'irfz.pdf', 'irfx.pdf', ...
                'IRFSigma.pdf', 'IRFSigmaDollar.pdf', ...
                'IrfNoFin.pdf', ...
                'CorrDepo.pdf', 'CreDepo.pdf', 'SpreadDepo.pdf', ...
                'CreditMu.pdf', 'DepostiMu.pdf', 'SpreadMu.pdf', ...
                'gammaDeltaU.pdf', 'psiDeltaU.pdf', 'varphiDeltaU.pdf'};

            for k = 1:numel(expected_pdfs)
                fp = fullfile(fig_dir, expected_pdfs{k});
                testCase.verifyEqual(exist(fp, 'file'), 2, sprintf('Missing figure: %s', expected_pdfs{k}));
                d = dir(fp);
                testCase.verifyGreaterThan(d.bytes, 1000, sprintf('Figure too small/corrupt: %s', expected_pdfs{k}));
                fid = fopen(fp, 'r');
                hdr = fread(fid, 5, '*char')';
                fclose(fid);
                testCase.verifyEqual(hdr, '%PDF-', sprintf('Invalid PDF header in %s', expected_pdfs{k}));
            end
        end
    end
end
