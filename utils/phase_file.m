function f = phase_file(cfg, k)
%PHASE_FILE  Path of the saved result of phase k: results/<case>/phaseK.mat.

f = fullfile(cfg.resultsDir, sprintf('phase%d.mat', k));
end
