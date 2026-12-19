function cs = subsystem_c(s, c)
%SUBSYSTEM_C  Parameters [q D] (q = 1/J) of a subsystem, from c = [J D].
%
%   cs = subsystem_c(s, c)   c is nInv x 2 [J D]; J = Inf gives q = 0.
%   Returns [] for subsystems that are not inverters.

if strcmp(s.kind, 'inv')
    cs = [1 / c(s.idx, 1), c(s.idx, 2)];
else
    cs = [];
end
end
