function S = load_phase(cfg, k)
%LOAD_PHASE  Load the saved result of phase k.

L = load(phase_file(cfg, k), 'S');
S = L.S;
end
