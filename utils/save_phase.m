function save_phase(cfg, k, S)
%SAVE_PHASE  Save the result S of phase k to results/<case>/phaseK.mat.

f = phase_file(cfg, k);
save(f, 'S');
log_msg(cfg, 'Saved %s', f);
end
