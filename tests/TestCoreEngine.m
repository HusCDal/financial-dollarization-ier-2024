classdef TestCoreEngine < matlab.unittest.TestCase
% TESTCOREENGINE Standalone unit tests for the +hhdoll core model & solver package.
%
% Purpose:
%   Verifies parameter validation, steady-state accuracy, standalone HP
%   filter precision, counterfactual immutability (zero global leakage),
%   and machine-precision numerical equivalence between the vectorized
%   3rd-order pruned simulator and Dynare's native `simult_`. Runs cleanly
%   without requiring `_legacy/` so CI / GitHub users can verify the repo.
%
% Inputs:
%   Compiled model built dynamically in `<repo_root>/build`.
%
% Outputs:
%   MATLAB unittest results (run via `runtests('tests/TestCoreEngine.m')`).

    properties (Constant)
        TOL_STRICT = 1e-12;
        TOL_SIM    = 1e-12;
    end

    properties
        BaseModel
    end

    methods (TestClassSetup)
        function setupModel(testCase)
            repo_dir = fileparts(fileparts(mfilename('fullpath')));
            addpath(repo_dir);
            addpath(fullfile(repo_dir, 'replication'));
            [params, ss_init] = hhdoll.model.default_params();
            testCase.BaseModel = hhdoll.model.compile_model(params, ss_init, fullfile(repo_dir, 'build'));
        end
    end

    methods (Test)
        function testParameterValidation(testCase)
            p = hhdoll.model.default_params();
            p2 = hhdoll.model.set_params(p, struct('sigma_ent', 0.30, 'beta', 0.99));
            testCase.verifyEqual(p2.sigma_ent, 0.30, 'AbsTol', 1e-15);
            testCase.verifyEqual(p2.mu_e, -0.30^2 / 2, 'AbsTol', 1e-15);
            testCase.verifyEqual(p2.Rfbar, 1 / 0.99, 'AbsTol', 1e-15);

            % Unknown field and non-finite values must throw
            testCase.verifyError(@() hhdoll.model.set_params(p, struct('not_a_param', 1)), ...
                'hhdoll:set_params:UnknownParam');
            testCase.verifyError(@() hhdoll.model.set_params(p, struct('psi', NaN)), ...
                'hhdoll:set_params:InvalidValue');
            testCase.verifyError(@() hhdoll.model.set_params(p, struct('psi', Inf)), ...
                'hhdoll:set_params:InvalidValue');
        end

        function testSteadyStateResiduals(testCase)
            p = hhdoll.model.default_params();
            [ss_vars, er, flag] = hhdoll.model.solve_steady_state(p);
            testCase.verifyGreaterThan(flag, 0);
            testCase.verifyLessThan(max(abs(er)), 1e-11);
            testCase.verifyGreaterThan(ss_vars.K, 0);
            testCase.verifyGreaterThan(ss_vars.C, 0);
            testCase.verifyGreaterThan(ss_vars.Y, 0);
            testCase.verifyGreaterThan(ss_vars.S, 0);
            testCase.verifyGreaterThan(ss_vars.N, 0);
        end

        function testHpFilterEquivalence(testCase)
            rng(42);
            y_col = cumsum(randn(250, 1));
            y_row = y_col';
            for lam = [16, 1600]
                [tr_new, cy_new] = hhdoll.utils.hp_filter(y_col, lam);
                [tr_dyn, cy_dyn] = sample_hp_filter(y_col, lam);
                testCase.verifyEqual(tr_new, tr_dyn, 'AbsTol', 1e-12);
                testCase.verifyEqual(cy_new, cy_dyn, 'AbsTol', 1e-12);

                [tr_row, cy_row] = hhdoll.utils.hp_filter(y_row, lam);
                testCase.verifyTrue(isrow(tr_row) && isrow(cy_row));
                testCase.verifyEqual(tr_row, tr_dyn', 'AbsTol', 1e-12);
            end
        end

        function testStochasticSteadyStateVsSimult(testCase)
            m = testCase.BaseModel;
            for burn = [200, 1000, 2000]
                ss_fast = hhdoll.sim.stochastic_steady_state(m, burn);
                yy_dyn  = simult_(m.M_, m.options_, m.oo_.steady_state, m.oo_.dr, zeros(burn, m.M_.exo_nbr), 3);
                ss_dyn  = yy_dyn(:, end);
                testCase.verifyEqual(ss_fast, ss_dyn, 'AbsTol', testCase.TOL_STRICT);
            end
        end

        function testVectorizedSimulatorVsSimult(testCase)
            m = testCase.BaseModel;
            ss = hhdoll.sim.stochastic_steady_state(m, 1000);

            % 1. Single-path 200-period comparison
            rng(2014);
            U_single = randn(200, m.M_.exo_nbr);
            y_fast = hhdoll.sim.simulate_pruned3(m, ss, U_single);
            y_dyn  = simult_(m.M_, m.options_, ss, m.oo_.dr, U_single, 3);
            testCase.verifyEqual(y_fast, y_dyn, 'AbsTol', testCase.TOL_SIM);

            % 2. Multi-path batched (B=25) comparison
            B = 25;
            T = 40;
            rng(999);
            U_batch = randn(T, m.M_.exo_nbr, B);
            Y_batch = hhdoll.sim.simulate_pruned3(m, ss, U_batch);
            Y_ref   = zeros(m.M_.endo_nbr, T + 1, B);
            for b = 1:B
                Y_ref(:, :, b) = simult_(m.M_, m.options_, ss, m.oo_.dr, U_batch(:, :, b), 3);
            end
            testCase.verifyEqual(Y_batch, Y_ref, 'AbsTol', testCase.TOL_SIM);

            % 3. Batched compute_girf vs serial simult_ GIRF on identical shocks
            shock_size = 0.0025 / m.params.sigma_Rf;
            girf_fast = hhdoll.sim.compute_girf(m, ss, 'e_Rf', shock_size, T, B, ...
                struct('shocks', U_batch, 'batch_size', 10));
            imp = zeros(T, m.M_.exo_nbr);
            imp(1, m.idx.exo.e_Rf) = shock_size;
            girf_sum = zeros(m.M_.endo_nbr, T + 1);
            for b = 1:B
                y1 = simult_(m.M_, m.options_, ss, m.oo_.dr, U_batch(:, :, b), 3);
                y2 = simult_(m.M_, m.options_, ss, m.oo_.dr, U_batch(:, :, b) + imp, 3);
                girf_sum = girf_sum + (y2 - y1);
            end
            girf_ref = girf_sum(:, 2:end) / B;
            testCase.verifyEqual(girf_fast, girf_ref, 'AbsTol', testCase.TOL_SIM);
        end

        function testCounterfactualApiIsolation(testCase)
            m0 = testCase.BaseModel;
            mu0 = m0.params.mu;
            ss0 = m0.oo_.steady_state;

            [m_alt, info] = hhdoll.model.resolve(m0, struct('mu', 0.05));
            testCase.verifyEqual(info(1), 0);
            testCase.verifyEqual(m_alt.params.mu, 0.05, 'AbsTol', 1e-15);
            % Base model must remain completely unmutated
            testCase.verifyEqual(m0.params.mu, mu0, 'AbsTol', 1e-15);
            testCase.verifyEqual(m0.oo_.steady_state, ss0, 'AbsTol', 0);
            % No leaked Dynare globals
            testCase.verifyEmpty(who('global', 'M_', 'oo_', 'options_'));
        end
    end
end
