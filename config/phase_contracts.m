function C = phase_contracts()
%PHASE_CONTRACTS  Required output fields of every phase.
%
%   C = phase_contracts()   C{k+1} lists the fields phase k must produce.
%
%   main_run_all checks each phase's output against this list before it
%   is saved, so a module that forgets a field stops at once instead of
%   breaking a later phase. 'local{}.x' means field x in every cell.
%   Units and meanings are in the help text of the module that sets them.

C = cell(1, 6);

% Phase 0 - model
C{1} = {'net.nInv', 'net.nx', 'net.qBox', 'net.Anet0', 'net.Anetq', 'net.T', 'net.N', ...
        'net.H', 'net.inv', 'net.lay', 'net.affineError', 'net.qRowError', 'net.decompError', ...
        'eq.x', 'eq.c0', 'eq.omegaStar', 'eq.prop1Error', 'eq.Ed', 'eq.summary'};

% Phase 1 - frozen-stable box and threat
C{2} = {'box.Jbox', 'box.certified', 'box.unseenMaxRe', 'box.solveInfo', ...
        'floq.anyUnstable', 'attack.destabFound', 'attack.gammaCrit'};

% Phase 2 - centralised J-certificate (Theorem 1, network storage) + decentralisation test
C{3} = {'kasis.pass', 'gammaCert', ...
        'cert.t', 'cert.gamma', 'cert.P0', 'cert.Pk', 'cert.delta', 'cert.epsLow', ...
        'cert.lamUp', 'cert.Jbox', 'cert.solveInfo', 'cert.worstCheck', 'cert.verified', 'cert.tGrid', ...
        'decentral.exists', 'decentral.proven', 'decentral.margin', 'decentral.fullMargin', ...
        'decentral.dual', 'certDeploy.t', 'certDeploy.delta', 'certDeploy.verified', 'tradeoff'};

% Phase 3 - network theorem, region Omega, Theorem 3
C{4} = {'netcheck.verified', 'netcheck.worst', 'omega.rOmega', ...
        'perf.feasible', 'perf.verified', 'perf.dPmaxCert'};

% Phase 4 - allocation
C{5} = {'alloc.solved', 'alloc.verified', 'alloc.t', 'alloc.gamma', 'alloc.delta', 'alloc.lamUp', ...
        'central.t', 'central.verified', 'gap'};

% Phase 5 - screening module and validation
C{6} = {'limits.Jbox', 'limits.gamma', 'limits.dtMax', 'dtBound.dtMax', ...
        'layers.B.defendedAllStable', 'layers.B.undefendedAnyUnstable', ...
        'layers.B.maxPeakRatio', 'layers.B.growthMeasure', 'layers.C.allRecertified'};
end
