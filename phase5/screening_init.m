function st = screening_init(J0, t0)
%SCREENING_INIT  Initial state of the screening module (see screening_module).
%
%   st = screening_init(J0, t0)

st = struct('cApp', J0, 'cTgt', J0, 'tLast', t0, 'lastSeq', 0, 'fault', false, ...
            'nAcc', 0, 'nRej', 0);
end
