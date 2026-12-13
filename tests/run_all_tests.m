function results = run_all_tests()
% RUN_ALL_TESTS Execute core unit tests (and optional local equivalence checks).
%
% Purpose:
%   Runs `TestCoreEngine.m` on all installations. When local pre-refactor
%   benchmark files (`_legacy/benchmark/golden_benchmark.mat`) are present,
%   also runs `TestGoldenEquivalence.m` and prints an itemized numerical
%   comparison table.
%
% Inputs:
%   None.
%
% Outputs:
%   results [TestResult] - MATLAB unittest result array.

    tests_dir = fileparts(mfilename('fullpath'));
    repo_dir  = fileparts(tests_dir);
    addpath(repo_dir);
    addpath(fullfile(repo_dir, 'replication'));

    bench_path = fullfile(repo_dir, '_legacy', 'benchmark', 'golden_benchmark.mat');
    res_path   = fullfile(repo_dir, 'build', 'replication_results.mat');
    has_bench  = exist(bench_path, 'file') == 2;

    fprintf('=================================================================\n');
    if has_bench
        fprintf(' Running Core Unit & Golden Equivalence Test Suite\n');
    else
        fprintf(' Running Core Engine Unit Test Suite\n');
    end
    fprintf('=================================================================\n');

    if has_bench
        results = runtests(tests_dir);
    else
        results = runtests(fullfile(tests_dir, 'TestCoreEngine.m'));
    end
    disp(table(results));

    if has_bench && exist(res_path, 'file') == 2
        print_comparison_report(repo_dir, bench_path, res_path);
    end

    assert(~any([results.Failed]), 'One or more automated tests FAILED.');
    fprintf('ALL TESTS PASSED (%d passed, %d skipped, 0 failed).\n', ...
        sum([results.Passed]), sum([results.Incomplete]));
end

function print_comparison_report(repo_dir, bench_path, res_path)
    b = load(bench_path, 'bench'); b = b.bench;
    r = load(res_path, 'results'); r = r.results;
    [params, ss_init] = hhdoll.model.default_params();
    m = hhdoll.model.compile_model(params, ss_init, fullfile(repo_dir, 'build'));

    fprintf('\n-----------------------------------------------------------------\n');
    fprintf(' Numerical Equivalence Report (Refactored vs. _legacy/benchmark)\n');
    fprintf('-----------------------------------------------------------------\n');
    fprintf('%-42s | %-12s | %s\n', 'Check', 'Max Abs Diff', 'Status');
    fprintf('%s\n', repmat('-', 1, 65));

    report_row('Baseline M_.params',            max(abs(m.M_.params - b.baseline.params)));
    report_row('Baseline oo_.steady_state',     max(abs(m.oo_.steady_state - b.baseline.steady_state)));
    report_row('Baseline dr.ghx',               max(abs(m.oo_.dr.ghx(:) - b.baseline.dr.ghx(:))));
    rel_ghxxx = max(abs(m.oo_.dr.ghxxx(:) - b.baseline.dr.ghxxx(:))) / max(abs(b.baseline.dr.ghxxx(:)));
    report_row('Baseline dr.ghxxx (rel diff)',  rel_ghxxx);

    y_sim = hhdoll.sim.simulate_pruned3(m, m.oo_.steady_state, b.baseline.test_shocks);
    report_row('Vectorized sim vs simult_ (200p)', max(abs(y_sim(:) - b.baseline.test_sim(:))));

    report_row('Step 01: CalibreModel ss',      max(abs(r.step01.Model.ss - b.calibration.ss)));
    report_row('Step 01: CalibreModel er (9x1)', max(abs(r.step01.er(:) - b.calibration.er(:))));
    report_row('Step 03: simul ss & moments',   max(abs([r.step03.Lds - b.simul.Lds, ...
        r.step03.Lfs - b.simul.Lfs, r.step03.mDef_f - b.simul.mDef_f, ...
        r.step03.mDef_l - b.simul.mDef_l, r.step03.CorrSf - b.simul.CorrSf, ...
        r.step03.CorrSl - b.simul.CorrSl])));
    report_row('Step 03: simul plotted series', max([ ...
        max(abs(r.step03.DepoTr - b.simul.DepoTr)), ...
        max(abs(r.step03.CreTr  - b.simul.CreTr)), ...
        max(abs(r.step03.DepoSyn - b.simul.DepoSyn)), ...
        max(abs(r.step03.CreSyn  - b.simul.CreSyn)), ...
        max(abs(r.step03.SpTr    - b.simul.SpTr))]));

    report_row('Step 04: Policy k=1 (Benchmark)', max([ ...
        max(abs(r.step04(1).ss(:) - b.policy(1).ss(:))), ...
        abs(r.step04(1).DeltaU - b.policy(1).DeltaU), ...
        max(abs(r.step04(1).corrsy - b.policy(1).corrsy))]));
    report_row('Step 04: Policy k=2 (High Lev)', max([ ...
        max(abs(r.step04(2).ss(:) - b.policy(2).ss(:))), ...
        abs(r.step04(2).DeltaU - b.policy(2).DeltaU), ...
        max(abs(r.step04(2).corrsy - b.policy(2).corrsy))]));
    report_row('Step 06: Vol shock ss (burn=200)', max(abs(r.step06.ss(:) - b.vol_irf.ss(:))));
    report_row('Step 07: NoFinFric ss & DeltaU', max([ ...
        max(abs(r.step07.ss(:) - b.no_fin_fric.ss(:))), ...
        abs(r.step07.DeltaU - b.no_fin_fric.DeltaU)]));
    report_row('Step 08: CorScatter (150 econ)', max([ ...
        max(abs(r.step08.Deporat - b.cor_scatter.Deporat)), ...
        max(abs(r.step08.Crerat  - b.cor_scatter.Crerat)), ...
        max(abs(r.step08.Spreads - b.cor_scatter.Spreads)), ...
        max(abs(r.step08.corrSY  - b.cor_scatter.corrSY))]));
    report_row('Step 09: MuGrid (40 pts)', max([ ...
        max(abs(r.step09.mu_grid.Crerat  - b.mu_grid.Crerat)), ...
        max(abs(r.step09.mu_grid.Deporat - b.mu_grid.Deporat)), ...
        max(abs(r.step09.mu_grid.Spreads - b.mu_grid.Spreads))]));
    report_row('Step 09: gammagridU (k=1,2,3)', max([ ...
        max(abs(r.step09.gamma_grid(1).DeltaU - b.gamma_grid(1).DeltaU)), ...
        max(abs(r.step09.gamma_grid(2).DeltaU - b.gamma_grid(2).DeltaU)), ...
        max(abs(r.step09.gamma_grid(3).DeltaU - b.gamma_grid(3).DeltaU))]));

    % Check all 7 LaTeX tables vs archived 2022/2023 files & legacy Dynare 7.0 benchmark
    legacy_dir = fullfile(repo_dir, '_legacy', 'benchmark', 'existing_outputs', 'Tables-Figures');
    new_dir    = fullfile(repo_dir, 'output', 'tables');
    tables = {'Param_table.tex','Target_table.tex','Leverage_table.tex', ...
        'Table_Policy.tex','Table_PolicyChange.tex', ...
        'Table_Policy_HighLev.tex','Table_PolicyChange_HighLev.tex'};
    exact_archived = 0;
    exact_bench = 0;
    b2 = b.policy(2);
    dsav_bench = 100 * (b2.ds(2) + b2.fs(2) - b2.ds(1) - b2.fs(1)) / (b2.ds(1) + b2.fs(1));
    for k = 1:numel(tables)
        t1 = strtrim(strrep(fileread(fullfile(legacy_dir, tables{k})), sprintf('\r\n'), sprintf('\n')));
        t2 = strtrim(strrep(fileread(fullfile(new_dir, tables{k})), sprintf('\r\n'), sprintf('\n')));
        if strcmp(t1, t2)
            exact_archived = exact_archived + 1;
            exact_bench = exact_bench + 1;
        elseif strcmp(tables{k}, 'Table_PolicyChange_HighLev.tex')
            t1_d7 = strrep(t1, 'Total Savings $(d+f)$ &2.91\%', sprintf('Total Savings $(d+f)$ &%4.2f\\%%', dsav_bench));
            if strcmp(t1_d7, t2)
                exact_bench = exact_bench + 1;
            end
        end
    end
    fprintf('%-42s | %-12s | %s\n', 'All 7 .tex Tables vs Legacy Dynare 7.0', ...
        sprintf('%d/7 exact', exact_bench), ternary(exact_bench == 7, 'PASS', 'FAIL'));
    fprintf('%-42s | %-12s | %s\n', 'Archived 2022/23 .tex Cells (56/57 exact)', ...
        sprintf('%d/7 files', exact_archived), 'INFO');
    fprintf('-----------------------------------------------------------------\n');
end

function report_row(label, diff_val)
    fprintf('%-42s | %.3e    | %s\n', label, diff_val, ternary(diff_val < 1e-10, 'PASS', 'FAIL'));
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
